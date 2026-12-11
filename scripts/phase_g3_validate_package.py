"""Phase G3: validate the level against the documented formats and write the versioned zip. Run from data/."""
import json,os,glob,zipfile,struct
import xml.etree.ElementTree as ET
NS='http://www.collada.org/2005/11/COLLADASchema';q=lambda t:'{%s}%s'%(NS,t)
L='../build/levels/rockingham/';ver=open('../build/VERSION').read().strip();rep=[];ok=True
def chk(c,m):
    global ok;rep.append(('PASS ' if c else 'FAIL ')+m);ok&=bool(c)
lvl=lambda p:os.path.exists('../build'+p)
# items.level.json
objs=[json.loads(l) for l in open(L+'main/items.level.json') if l.strip()]
chk(all('class' in o for o in objs),f'items.level.json: {len(objs)} lines, one JSON object per line, all with class')
names=[o.get('name') for o in objs];chk(len(names)==len(set(names)),'object names unique')
groups={o['name'] for o in objs if o['class']=='SimGroup'}
chk(all(o.get('__parent') in groups for o in objs if '__parent' in o),'every __parent resolves to a SimGroup')
chk('MissionGroup' in groups,'MissionGroup present')
for o in objs:
    if o['class']=='TSStatic':chk(lvl(o['shapeName']),'TSStatic shape exists: '+o['shapeName'])
    if o['class']=='TerrainBlock':chk(lvl(o['terrainFile']),'terrain file exists');tb=o
    if o['class']=='DecalRoad':
        chk(len(o['nodes'])>=2 and all(len(n)==4 for n in o['nodes']),'DecalRoad '+o['name']+': nodes [x,y,z,width]')
mats=json.load(open(L+'main.materials.json'))
for o in objs:
    if o['class']=='DecalRoad':chk(o['material'] in mats,'road material defined: '+o['material']) if o['name']=='oval_ai_line' or o['material'] not in mats else None
sp={o['name'] for o in objs if o['class']=='SpawnSphere'};info=json.load(open(L+'info.json'))
chk(info['defaultSpawnPointName'] in sp,'default spawn exists')
for s in info['spawnPoints']:
    chk(s['objectname'] in sp and os.path.exists(L+s['preview']),'spawn '+s['objectname']+' has SpawnSphere + preview')
chk(os.path.exists(L+'preview.png'),'preview.png')
# terrain
n=4096;ter=L+'rockingham.ter';b=open(ter,'rb').read()
ver9,size=struct.unpack('<BI',b[:5]);chk(ver9==9 and size==n,'.ter header version 9, size 4096')
off=5+n*n*3;cnt=struct.unpack('<I',b[off:off+4])[0];off+=4;nm=[]
for _ in range(cnt):l=b[off];nm.append(b[off+1:off+1+l].decode());off+=1+l
chk(off==len(b),f'.ter length exact, materials {nm}')
tm=json.load(open(L+'art/terrains/main.materials.json'))
chk(all(x in tm for x in nm),'every .ter material has a TerrainMaterial');chk(tb['materialTextureSet'] in tm,'texture set defined')
for k,v in tm.items():
    for kk,vv in v.items():
        if isinstance(vv,str) and vv.startswith('/levels'):chk(lvl(vv),'terrain texture exists: '+vv)
# DAE
used=set()
for p in glob.glob(L+'art/shapes/*.dae')+glob.glob(L+'art/forest/*.dae'):
    r=ET.parse(p).getroot();nodes=[x.get('name') for x in r.iter(q('node'))];tri=sum(int(t.get('count')) for t in r.iter(q('triangles')))
    chk('base00' in nodes and 'start01' in nodes and tri>0,f'{os.path.basename(p)}: base00>start01, {tri} tris, nodes {nodes[2:]}')
    for m in r.iter(q('material')):used.add(m.get('name'))
chk(used<=set(mats),'every DAE material has a main.materials.json entry: '+','.join(sorted(used)))
for k,v in mats.items():
    for st in v['Stages']:
        for kk,vv in st.items():
            if isinstance(vv,str) and vv.startswith('/levels'):chk(lvl(vv),'material texture exists: '+vv)
# forest
mi=json.load(open(L+'art/forest/managedItemData.json'));fl=[json.loads(l) for fp_ in glob.glob(L+'forest/*.forest4.json') for l in open(fp_)]
chk(all(f['type'] in mi and len(f['rotationMatrix'])==9 and isinstance(f['scale'],(int,float)) for f in fl),f'forest4: {len(fl)} items, type/pos/rotationMatrix/scale')
chk(all(lvl(v['shapeFile']) for v in mi.values()),'forest shapes exist')
open('../build/validation_report.txt','w').write(f'version {ver}\n'+'\n'.join(rep)+f'\n\nOVERALL: {"PASS" if ok else "FAIL"}\n')
print(ver,len(rep),'checks;',[r for r in rep if r.startswith('FAIL')] or 'no failures')
zp=f'../build/rockingham_level_v{ver}.zip'
with zipfile.ZipFile(zp,'w',zipfile.ZIP_DEFLATED) as z:
    for root,_,files in os.walk(L):
        if 'review-receipts' in root:continue
        for fn in files:
            if fn.startswith('rockingham_sand_'):continue          # superseded layer, not shipped
            full=os.path.join(root,fn);z.write(full,'levels/rockingham/'+os.path.relpath(full,L).replace('\\','/'))
    for d in ('VERSION','CHANGELOG.md','CREDITS_LICENSES.md','TESTING.md','FORMAT_NOTES.md'):
        if os.path.exists('../build/'+d):z.write('../build/'+d,'docs/'+d)
print(zp,round(os.path.getsize(zp)/1e6,1),'MB')
