"""Phase G2: assemble the level per the BeamNG docs (items.level.json, DAE node layout, materials, forest, spawns, info). Run from data/."""
import json,os,re,shutil,glob,math,uuid,copy
import numpy as np
import xml.etree.ElementTree as ET
from PIL import Image,ImageDraw
Image.MAX_IMAGE_PIXELS=None
FT=0.3048006096
L='../build/levels/rockingham/';SH=L+'art/shapes/';TX=L+'art/textures/';SRC='../build/art_src/'
SPAWN_FORWARD_SIGN=1.0     # set to -1.0 if cars spawn facing backwards in game (BeamNG SpawnSphere forward axis is not documented)
NS='http://www.collada.org/2005/11/COLLADASchema';ET.register_namespace('',NS);q=lambda t:'{%s}%s'%(NS,t)
# ------------------------------------------------------------------ 1. DAE: base00 > start01 > mesh(_aNN) + Colmesh-1
def build_dae(vis,col,out,meshname):
    a=ET.parse(vis);ra=a.getroot();ga=ra.find(q('library_geometries'))
    vg=list(ga)[0];vgid=vg.get('id')
    cgid=None
    if col:
        rb=ET.parse(col).getroot()
        cg=list(rb.find(q('library_geometries')))[0];cg.set('id','Colmesh-1-mesh');cg.set('name','Colmesh-1');cgid='Colmesh-1-mesh'
        for el in cg.iter():
            for k in ('id','source','url'):
                v=el.get(k)
                if v:el.set(k,v.replace('Colmesh-1-','Colmesh-1-'))
        ga.append(cg)
        for tag in ('library_materials','library_effects'):
            la=ra.find(q(tag));have={e.get('id') for e in la}
            for e in rb.find(q(tag)):
                if e.get('id') not in have:la.append(e)
    vs=ra.find(q('library_visual_scenes'));scene=vs.find(q('visual_scene'))
    old=list(scene);im=old[0].find(q('instance_geometry'));scene.remove(old[0])
    base=ET.SubElement(scene,q('node'),id='base00',name='base00',type='NODE')
    start=ET.SubElement(base,q('node'),id='start01',name='start01',type='NODE')
    mn=ET.SubElement(start,q('node'),id=meshname+'_a2',name=meshname+'_a2',type='NODE');mn.append(im)
    if col:
        cn=ET.SubElement(start,q('node'),id='Colmesh-1',name='Colmesh-1',type='NODE')
        ig=ET.SubElement(cn,q('instance_geometry'),url='#'+cgid)
    a.write(out,xml_declaration=True,encoding='utf-8')
os.makedirs(SH,exist_ok=True)
# restore sources if a previous run already moved them
S=lambda n:SRC+n+'.dae'
for old in glob.glob(SH+'*.dae'):
    b=os.path.basename(old)
    if not os.path.exists(SRC+b) and b in('rockingham_startline.dae',):shutil.copy(old,SRC+b)
jobs=[('rockingham_oval_surface','rockingham_oval_collision','rockingham_oval'),('rockingham_walls','rockingham_walls_collision','rockingham_walls'),
      ('rockingham_fence','rockingham_fence_collision','rockingham_fence'),('rockingham_track_infield','rockingham_track_infield_collision','rockingham_track_infield'),('rockingham_track_short','rockingham_track_short_collision','rockingham_track_short'),('rockingham_track_drag','rockingham_track_drag_collision','rockingham_track_drag'),('rockingham_track_pit','rockingham_track_pit_collision','rockingham_track_pit'),('rockingham_roads_asphalt','rockingham_roads_asphalt_collision','rockingham_roads_asphalt'),('rockingham_roads_dirt','rockingham_roads_dirt_collision','rockingham_roads_dirt'),('rockingham_verges','rockingham_verges_collision','rockingham_verges'),('rockingham_tunnels','rockingham_tunnels_collision','rockingham_tunnels'),
      ('rockingham_startline',None,'rockingham_startline'),('rockingham_lines',None,'rockingham_lines'),('rockingham_gantries','rockingham_gantries_collision','rockingham_gantries')]
BM=json.load(open(SRC+'buildings_manifest.json'))
for f in glob.glob(SH+'bld_*.dae')+glob.glob(SH+'rockingham_buildings.dae'):os.remove(f)
for b_ in BM:jobs.append(('bld_%02d'%b_['id'],'bld_%02d_collision'%b_['id'],b_['name']))
for v,c,o in jobs:
    build_dae(S(v),S(c) if c else None,SH+o+'.dae',o)
for stale in ('rockingham_oval_surface.dae','rockingham_oval_collision.dae'):
    p=SH+stale
    if os.path.exists(p):os.remove(p)
for pn in ('rockingham_pine','rockingham_pine2','rockingham_shrub','rockingham_shrub2','rockingham_tuft'):      # raw model written by phase_e2; restructure it (keep a source copy)
    fp=L+f'art/forest/{pn}.dae'
    if 'base00' not in open(fp).read():shutil.copy(fp,SRC+pn+'.dae')
    build_dae(SRC+pn+'.dae',None,fp,pn)
# ------------------------------------------------------------------ 2. textures -> PNG, materials -> levels/rockingham/main.materials.json
TD=L+'art/textures/';SETS={'asphalt':'Asphalt010','asphalt_old':'Asphalt015','cap':'Grass006','pine_bark':'Bark012','concrete':'Concrete034','building_wall':'Concrete048','roof':'CorrugatedSteel009','grandstand':'CorrugatedSteel007A','dirt_road':'Ground079S'}
for f in glob.glob(TD+'*.jpg'):os.remove(f)
for nm,sid in SETS.items():
    for suffix,tag,mode in (('Color','color','RGB'),('NormalDX','normal','RGB'),('Roughness','data','L')):
        im=Image.open(f'tex_dl/{sid}/{sid}_1K-JPG_{suffix}.jpg').convert(mode);im.save(TD+f'rockingham_{nm}.{tag}.png')
Image.new('RGBA',(16,16),(0,0,0,0)).save(TD+'rockingham_clear.color.png')
for f in ('rockingham_fence_BaseColorA.png','rockingham_seats_Color.png','rockingham_startline_Color.png'):
    if os.path.exists(TD+f):os.replace(TD+f,TD+f.replace('_BaseColorA.png','.color.png').replace('_Color.png','.color.png'))
P='/levels/rockingham/art/textures/'
def pbr(nm,metal=0.0):
    return {"name":nm,"class":"Material","mapTo":nm,"version":1.5,"Stages":[{"baseColorMap":P+f"{nm}.color.png","normalMap":P+f"{nm}.normal.png","roughnessMap":P+f"{nm}.data.png","metallicFactor":metal,"roughnessFactor":1.0,"useAnisotropic":True},{},{},{}]}
def flat(nm,col,rough=1.0):
    return {"name":nm,"class":"Material","mapTo":nm,"version":1.5,"Stages":[{"baseColorFactor":col+[1.0],"metallicFactor":0.0,"roughnessFactor":rough},{},{},{}]}
def tex(nm,f,**kw):
    d={"name":nm,"class":"Material","mapTo":nm,"version":1.5,"Stages":[dict({"baseColorMap":P+f,"metallicFactor":0.0,"roughnessFactor":0.8},**kw),{},{},{}]};return d
M={}
GT={'asphalt':'ASPHALT','asphalt_old':'ASPHALT','dirt_road':'DIRT','cap':'GRASS','concrete':'CONCRETE'}   # groundType key: UI feature 'Ground Type' is documented, the JSON spelling is not -> UNVERIFIED
for nm,met in (('asphalt',0),('asphalt_old',0),('cap',0),('pine_bark',0),('concrete',0),('building_wall',0),('roof',0.6),('grandstand',0.6),('dirt_road',0)):M['rockingham_'+nm]=pbr('rockingham_'+nm,met);M['rockingham_'+nm].update(({'groundType':GT[nm]} if nm in GT else {}))
for nm_ in ('office','shed','block'):M['rockingham_facade_'+nm_]=tex('rockingham_facade_'+nm_,'rockingham_facade_'+nm_+'.color.png')
M['rockingham_roof_flat']=flat('rockingham_roof_flat',[0.48,0.48,0.5],0.9)
M['rockingham_startline']=tex('rockingham_startline','rockingham_startline.color.png')
M['rockingham_clear']=tex('rockingham_clear','rockingham_clear.color.png',translucent=True);M['rockingham_clear']['translucent']=True
M['rockingham_seats']=tex('rockingham_seats','rockingham_seats.color.png')
# alpha-cut materials: the texture's alpha channel is split into a grayscale opacityMap (BeamNG v1.5 `opacityMap`, per docs) + RGB colour
def alpha_mat(nm,ref=110):
    f=TD+nm+'.color.png';im=Image.open(f)
    if im.mode=='RGBA':
        im.convert('RGB').save(f);im.getchannel('A').save(TD+nm+'.data_o.png')
    d=tex(nm,nm+'.color.png',alphaRef=ref);d['Stages'][0]['opacityMap']=P+nm+'.data_o.png'
    d.update(alphaTest=True,alphaRef=ref,doubleSided=True,translucent=False,castShadows=True);return d
for nm_ in ('rockingham_fence','rockingham_pine_needles','rockingham_shrub','rockingham_tuft'):
    if os.path.exists(TD+nm_+'.color.png'):M[nm_]=alpha_mat(nm_)
for nm_,col_ in (('rockingham_line_white',[0.92,0.92,0.9]),('rockingham_line_yellow',[0.9,0.68,0.05]),('rockingham_steel',[0.55,0.56,0.58]),('rockingham_fence_post',[0.35,0.36,0.38])):M[nm_]=flat(nm_,col_,0.6)
json.dump(M,open(L+'main.materials.json','w'),indent=1)
for old in (SH+'materials.json',):
    if os.path.exists(old):os.remove(old)
# ------------------------------------------------------------------ 3. forest -> forest/*.forest4.json (docs format)
os.makedirs(L+'forest',exist_ok=True)
for sname,oname in (('rockingham.forest4.json','rockingham_pine.forest4.json'),('rockingham_veg.forest4.json','rockingham_veg.forest4.json')):
    src=L+'art/forest/'+sname
    if not os.path.exists(src):continue
    out=open(L+'forest/'+oname,'w');n=0
    for ln in open(src):
        d=json.loads(ln);qz,qw=d['rotQuat'][2],d['rotQuat'][3];th=2*math.atan2(qz,qw);c,s=math.cos(th),math.sin(th)
        out.write(json.dumps({"type":d["type"],"pos":d['pos'],"rotationMatrix":[round(c,4),round(-s,4),0,round(s,4),round(c,4),0,0,0,1],"scale":d['scale']})+'\n');n+=1
    out.close();os.remove(src);print('forest items',oname,n)
json.dump({n_:{"class":"ForestItemData","internalName":n_,"shapeFile":f"/levels/rockingham/art/forest/{n_}.dae","radius":0.3,"collidable":True,"mass":400,"windScale":0.6,"trunkBendScale":0.3,"branchAmp":0.5,"detailAmp":0.1,"detailFreq":1} for n_ in ('rockingham_pine','rockingham_pine2')},open(L+'art/forest/managedItemData.json','w'),indent=1)
_mi=json.load(open(L+'art/forest/managedItemData.json'))
for n_ in ('rockingham_shrub','rockingham_shrub2','rockingham_tuft'):_mi[n_]={"class":"ForestItemData","internalName":n_,"shapeFile":f"/levels/rockingham/art/forest/{n_}.dae","radius":0.3,"collidable":False,"mass":5,"windScale":1.0,"trunkBendScale":0.0,"branchAmp":0.2,"detailAmp":0.1,"detailFreq":1}
json.dump(_mi,open(L+'art/forest/managedItemData.json','w'),indent=1)
# ------------------------------------------------------------------ 4. spawn points
p=np.load('oval_midline_profiles.npz');X,Y,nx,ny,pr=p['X'],p['Y'],p['nx'],p['ny'],p['prof'];n=len(X)
Zt=np.load('../build/terrain4096_z.npy').astype('f8')
from scipy.ndimage import map_coordinates
zt=lambda xm,ym:float(map_coordinates(Zt,[np.array([ym+2048-.5]),np.array([xm+2348-.5])],order=1,mode='nearest')[0])
def rot(fx,fy):
    f=np.array([fx,fy])*SPAWN_FORWARD_SIGN;f=f/np.hypot(*f);r=np.array([f[1],-f[0]])
    return [round(float(v),5) for v in (r[0],f[0],0,r[1],f[1],0,0,0,1)]
def oval_spot(station_ft,d_ft=0.0):
    i=int(round(station_ft/2))%n;t=np.array([X[(i+1)%n]-X[i-1],Y[(i+1)%n]-Y[i-1]]);t/=np.hypot(*t)
    di=np.clip(d_ft+70,0,139.99);i0=int(di);fr=di-i0;z=(pr[i,i0]*(1-fr)+pr[i,i0+1]*fr)*FT
    return [(X[i]+nx[i]*d_ft)*FT,(Y[i]+ny[i]*d_ft)*FT,z+0.7],t
roads=json.load(open(L+'roads.json'));meta=json.load(open(L+'roads_meta.json'));byname={m['name']:r for r,m in zip(roads,meta)}
SP=[]
pos,t=oval_spot(1438-80);SP.append(('spawns_startfinish','Start/finish line','Main stand, frontstretch, 24 m behind the start/finish line, facing the direction of the race (anticlockwise).',pos,t))
pe=byname['pit_entrance'];a,b=np.array(pe[-1][:2]),np.array(pe[-2][:2]);t=(np.array(pe[0][:2])-a);t/=np.hypot(*t)
SP.append(('spawns_track_entrance','Track entrance (pit entrance)','Pit entrance road, facing the pit lane.',[a[0],a[1],zt(*a)+0.7],t))
ln=byname['dragway_lane_A'];a=np.array(ln[0][:2])+np.array([-15*FT,0]);b=np.array(ln[3][:2]);t=b-np.array(ln[0][:2]);t/=np.hypot(*t)
SP.append(('spawns_drag_start','Drag strip start','Drag strip lane A, staging area at the east end, facing west down the strip.',[a[0],a[1],zt(*a)+0.7],t))
sl=byname['short_track_link'];a=np.array(sl[0][:2]);b=np.array(sl[-1][:2]);t=b-a;t/=np.hypot(*t);a=a+t*30*FT
SP.append(('spawns_small_track_entrance','Small track entrance','Link road from the apron into the south short tracks, facing the tracks.',[a[0],a[1],zt(*a)+0.7],t))
# preview images
mos=np.load('ortho/mosaic_2ft.npy')
def preview(name,pos,t,half=450,ox=0,oy=0):
    cx,cy=pos[0]/FT,pos[1]/FT
    x0,x1,y0,y1=cx-half,cx+half,cy-half,cy+half
    c=mos[int((3800-y1)/2):int((3800-y0)/2),int((x0+7200)/2):int((x1+7200)/2)]
    im=Image.fromarray(c).resize((512,512));d=ImageDraw.Draw(im);px,py=256,256;ex,ey=px+t[0]*60,py-t[1]*60
    d.ellipse([px-7,py-7,px+7,py+7],outline=(255,40,40),width=3);d.line([px,py,ex,ey],fill=(255,40,40),width=3)
    im.save(L+name+'.jpg',quality=88)
for nm,title,desc,pos,t in SP:preview(nm,pos,t)
ov=Image.open('ortho/oval_05ft.jpg').resize((1280,747)).convert('RGB');ov.save(L+'preview.png')
# ------------------------------------------------------------------ 5. level objects: one flat main/items.level.json (MissionGroup + __parent)
objs=[];G='MissionGroup';I3=[1,0,0,0,1,0,0,0,1]
objs.append({"class":"SimGroup","name":G,"enabled":"1"})
def A(d):d['__parent']=G;objs.append(d)
A({"class":"LevelInfo","name":"theLevelInfo","nearClip":0.1,"visibleDistance":4500,"fogDensity":0.0006,"fogAtmosphereHeight":800,"gravity":-9.80665,"canvasClearColor":[0,0,0,255]})
A({"class":"TimeOfDay","name":"tod","axisTilt":23.44,"dayLength":1800,"startTime":0,"time":0,"play":False,"latitude":34.97,"longitude":-79.6,"year":2026,"month":6,"day":20,"utcOffset":"-4","celestialProfile":"earth","position":[0,0,0],"rotationMatrix":I3,"scale":[1,1,1]})
A({"name":"sunsky","class":"ScatterSky"})
A({"name":"clouds","class":"CloudLayer","coverage":0.2,"windSpeed":0.03,"windDirection":[1,0],"altitudeKm":4})
bp=json.load(open('../build/terrain_block_params.json'))
A({"class":"TerrainBlock","name":"theTerrain","terrainFile":"/levels/rockingham/rockingham.ter","materialTextureSet":"rockingham_TerrainMaterialTextureSet","squareSize":1,"maxHeight":bp['max_height'],"screenError":16,"castShadows":True,"position":bp['position'],"rotationMatrix":I3})
A({"class":"Forest","name":"theForest","position":[0,0,0],"rotationMatrix":I3,"scale":[1,1,1]})
for nm,shape,coll in (('oval_surface','rockingham_oval','Collision Mesh'),('walls','rockingham_walls','Collision Mesh'),('catch_fence','rockingham_fence','Collision Mesh'),('track_infield','rockingham_track_infield','Collision Mesh'),('track_short','rockingham_track_short','Collision Mesh'),('track_drag','rockingham_track_drag','Collision Mesh'),('track_pit','rockingham_track_pit','Collision Mesh'),('roads_asphalt','rockingham_roads_asphalt','Collision Mesh'),('roads_dirt','rockingham_roads_dirt','Collision Mesh'),('verges','rockingham_verges','Collision Mesh'),('tunnels','rockingham_tunnels','Collision Mesh'),('gantries','rockingham_gantries','Collision Mesh'),('lane_lines','rockingham_lines','None'),('start_line','rockingham_startline','None')):
    A({"class":"TSStatic","name":nm,"shapeName":f"/levels/rockingham/art/shapes/{shape}.dae","position":[0,0,0],"rotationMatrix":I3,"scale":[1,1,1],"collisionType":coll,"decalType":coll,"isRenderEnabled":True})
for b_ in BM:
    A({"class":"TSStatic","name":'building_%02d'%b_['id']+('_stand' if b_['stand'] else ''),"shapeName":f"/levels/rockingham/art/shapes/{b_['name']}.dae","position":[round(b_['pos'][0],3),round(b_['pos'][1],3),0.0],"rotationMatrix":I3,"scale":[1,1,1],"collisionType":"Collision Mesh","decalType":"Collision Mesh","isRenderEnabled":True})
for nm,title,desc,pos,t in SP:
    A({"class":"SpawnSphere","name":nm,"position":[round(float(v),3) for v in pos],"rotationMatrix":rot(*t),"scale":[1,1,1],"dataBlock":"SpawnSphereMarker"})
ai=json.load(open(L+'ai_paths.json'))[0]
A({"class":"DecalRoad","name":"oval_ai_line","material":"rockingham_clear","nodes":[[x,y,z,w] for x,y,z,w in ai['nodes']],"looped":True,"improvedSpline":True,"smoothness":0.5,"detail":0.1,"drivability":1,"overObjects":True,"renderPriority":5,"textureLength":8,"autoLanes":True,"oneWay":False})
nroad=0
for r,m in zip(roads,meta):
    if len(r)<2 or m['region']=='infield_course' and False:continue
    surf=m.get('surface','asphalt');drv=m.get('drivable',True)
    mat={'asphalt':'rockingham_asphalt','dirt':'rockingham_dirt_road','concrete':'rockingham_concrete'}.get(surf,'rockingham_asphalt')
    if True:mat='rockingham_clear'   # drawn by the rockingham_roads_*/track_* meshes; decal kept for AI/nav only
    dr=1 if (drv and m['region']!='imagery_roads') else (0.5 if drv else -1)
    A({"class":"DecalRoad","name":m['name'],"material":mat,"nodes":[[round(x,3),round(y,3),round(z,3),round(w,2)] for x,y,z,w in r],"improvedSpline":True,"smoothness":0.5,"detail":0.1,"drivability":dr,"overObjects":False,"renderPriority":10,"textureLength":8,"autoLanes":True,"oneWay":False,"hiddenInNavi":not drv});nroad+=1
os.makedirs(L+'main',exist_ok=True);os.makedirs(L+'main/MissionGroup',exist_ok=True);open(L+'main/MissionGroup/items.level.json','w').close()
with open(L+'main/items.level.json','w') as f:
    for o in objs:f.write(json.dumps(o)+'\n')
print('objects',len(objs),'roads',nroad)
# ------------------------------------------------------------------ 6. info.json
info={"title":"NC Sandhills High-Banked D-Oval v"+open("../build/VERSION").read().strip(),"description":"High-banked 0.97 mi D-shaped oval with infield road course, pit road, short tracks, drag strip and public roads, built from public NC LiDAR and orthophotos. Unofficial; no track marks or logos.",
 "authors":"","defaultSpawnPointName":"spawns_startfinish","size":[4096,4096],"previews":["preview.png"],"country":"united_states","region":"northAmerica",
 "roadRules":{"rightHandDrive":False,"turnOnRed":True},"supportsTraffic":False,
 "spawnPoints":[{"translationId":t,"description":d,"objectname":nm,"preview":nm+".jpg"} for nm,t,d,_,_ in SP]}
json.dump(info,open(L+'info.json','w'),indent=1)
json.dump({nm:dict(pos=[round(float(v),2) for v in pos],forward=[round(float(v),4) for v in t]) for nm,_,_,pos,t in SP},open('../build/spawn_points.json','w'),indent=1)
print({nm:[round(float(v),1) for v in pos] for nm,_,_,pos,_ in SP})
