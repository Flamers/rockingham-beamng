"""Phase G1: paint terrain layers from the orthophoto + roads, write .ter (v9), .terrain.json, terrain materials. Run from data/."""
import numpy as np,json,struct,os,glob
from PIL import Image,ImageDraw
from scipy import ndimage as ndi
Image.MAX_IMAGE_PIXELS=None
FT=0.3048006096;N=4096;X0=-2348.0;Y0=-2048.0
L='../build/levels/rockingham/'
# ---- mosaic of 4 ft/px orthophoto: x -7800..5800 ft, y -6800..6800 ft (row 0 = north)
M=np.zeros((3400,3400,3),np.uint8)
for xb in (-7800,-1000):
    for yb in (-6800,0):
        im=np.asarray(Image.open(f'ortho/full/f_{xb}_{yb}.jpg').convert('RGB'));c=(xb+7800)//4;r=(6800-(yb+6800))//4
        M[r:r+1700,c:c+1700]=im
# ---- sample at terrain cell centres (1 m): terrain row j (south=0) -> y
xm=X0+np.arange(N)+0.5;ym=Y0+np.arange(N)+0.5
col=((xm/FT+7800)/4).clip(0,3399.99);row=((6800-ym/FT)/4).clip(0,3399.99)
from scipy.ndimage import map_coordinates
rgb=np.stack([map_coordinates(M[...,k].astype('f4'),np.meshgrid(row,col,indexing='ij'),order=1) for k in range(3)],-1)/255.0
R,G,B=rgb[...,0],rgb[...,1],rgb[...,2];V=rgb.max(-1);S=(V-rgb.min(-1))/np.maximum(V,1e-3)
veg=((G-R)>0.012)|(V<0.27)
grey=(np.abs(R-B)<0.05)&(np.abs(R-G)<0.045)&(V>0.30)&(V<0.82)&(S<0.14)&~veg
# imagery grey is only trusted as pavement when the LiDAR intensity also says asphalt, it is not under tree cover, and it forms a real pad (>= 600 m2):
# this removes the asphalt patches that used to appear in the woods
la=np.array(Image.open(L+'mask_asphalt_4096.png'))[::-1]>0
_tr=np.load('trees.npz');tmask=np.zeros((N,N),bool)
_ix=((_tr['x']*FT-X0)).astype(int);_iy=((_tr['y']*FT-Y0)).astype(int);_k=(_ix>=0)&(_ix<N)&(_iy>=0)&(_iy<N);tmask[_iy[_k],_ix[_k]]=True
tmask=ndi.binary_dilation(tmask,iterations=6)
g0=grey.sum();grey=grey&la&~tmask
_cl,_nc=ndi.label(grey);_sz=np.bincount(_cl.ravel());_sz[0]=0;grey=(_sz>=600)[_cl]
print('imagery-grey pixels',int(g0),'-> kept as pavement',int(grey.sum()))
lab=np.full((N,N),1,np.uint8)          # 0 dark grass (vegetated) 1 mown lawn / open ground 2 asphalt 3 gravel
lab[veg]=0;lab[grey]=2
# majority smoothing to remove speckle
def mode(a,k=7):
    cnt=np.stack([ndi.uniform_filter((a==i).astype('f4'),k) for i in range(4)],0);return cnt.argmax(0).astype(np.uint8)
lab=mode(lab,9)
# ---- overlay roads (asphalt -> 2, dirt -> 3) and track footprints
roads=json.load(open(L+'roads.json'));meta=json.load(open(L+'roads_meta.json'));SURF_OV=json.load(open('../build/road_surface_overrides.json'))
paint=Image.fromarray(np.zeros((N,N),np.uint8))
dr=ImageDraw.Draw(paint)
def ij(x,y):return ((x-X0),(N-(y-Y0)))        # image row 0 = north for drawing
for r,m in zip(roads,meta):                  # asphalt first ...
    if SURF_OV.get(m['name'],m.get('surface'))=='dirt':continue
    w=max(m['width_m']*0.9,2.5)        # fallback paint stays inside the road mesh (no painted asphalt border beyond it)
    pts=[ij(n[0],n[1]) for n in r]
    for a,b in zip(pts[:-1],pts[1:]):dr.line([a,b],fill=2,width=int(round(w)))
import os as _os
if _os.path.exists('../build/dirt_pieces.json'):    # ... then dirt, from the pieces actually meshed (trimmed away from asphalt), never over asphalt
    pa0=np.asarray(paint).copy()
    for dp in json.load(open('../build/dirt_pieces.json')):
        pts=[ij(x,y) for x,y in dp['xy']];w=max(float(np.mean(dp['w']))*0.9,2.5)
        for a,b in zip(pts[:-1],pts[1:]):dr.line([a,b],fill=3,width=int(round(w)))
    pn=np.asarray(paint).copy();pn[pa0==2]=2;paint=Image.fromarray(pn)
pa=np.asarray(paint)[::-1]                    # -> row 0 south
lab[pa==2]=2;lab[pa==3]=3
tm=np.array(Image.open(L+'mask_track_carve_4096.png'))
tm=tm[::-1]>100 if tm.ndim==2 else tm[::-1,:,0]>100
lab[ndi.binary_dilation(tm,iterations=1)]=2
# buildings must not be painted into the terrain (roofs are real meshes): replace footprints with the surrounding ground label
Bj=json.load(open('buildings_v2.json'));bimg=Image.new('L',(N,N),0);bd=ImageDraw.Draw(bimg)
for b_ in Bj:bd.polygon([ij(x*FT,y*FT) for x,y in b_['hull']],fill=255)
bm_=np.asarray(bimg)[::-1]>0;bm_=ndi.binary_dilation(bm_,iterations=2)
ii_=ndi.distance_transform_edt(bm_,return_distances=False,return_indices=True);lab=np.where(bm_,lab[tuple(ii_)],lab)
# smooth every class boundary (anti-jag): gaussian-blurred one-hot, argmax
oh=np.stack([ndi.gaussian_filter((lab==i).astype('f4'),1.8) for i in range(4)],0);lab=oh.argmax(0).astype(np.uint8)
np.save('../build/terrain_labels.npy',lab)
print('layer fractions',[round(float((lab==i).mean()),3) for i in range(4)])
names=['rockingham_grass','rockingham_lawn','rockingham_asphalt','rockingham_gravel']
Image.fromarray((np.array([[40,100,40],[110,170,70],[90,90,95],[235,235,225]],np.uint8)[lab])[::-1]).resize((1024,1024)).save('../build/terrain_layers_preview.png')
# ---- heights -> u16
Z=np.load('../build/terrain4096_z.npy').astype('f8')
BASE=80.0;MAXH=66.0;sc=MAXH/65536.0
H=np.clip(np.rint((Z-BASE)/sc),0,65535).astype('<u2')
assert Z.min()>=BASE and Z.max()<BASE+MAXH
ter=L+'rockingham.ter'
with open(ter,'wb') as f:
    f.write(struct.pack('<B',9));f.write(struct.pack('<I',N));f.write(H.tobytes());f.write(lab.astype(np.uint8).tobytes())
    f.write(struct.pack('<I',len(names)))
    for nm in names:b=nm.encode('utf-8');f.write(struct.pack('<B',len(b)));f.write(b)
exp=5+N*N*3+4+sum(1+len(n) for n in names);print('ter bytes',os.path.getsize(ter),'expected',exp)
json.dump({"version":9,"datafile":"/levels/rockingham/rockingham.ter","size":N,"heightMapSize":N*N,"heightMapItemSize":2,"layerMapSize":N*N,"layerMapItemSize":1,"materials":names,
           "_note":"written by scripts/phase_g1_terrain_paint.py; row 0 = south (min y). Metadata only; the engine reads the .ter"},open(L+'rockingham.terrain.json','w'),indent=1)
json.dump({'base_z':BASE,'max_height':MAXH,'position':[X0,Y0,BASE]},open('../build/terrain_block_params.json','w'))
# ---- terrain textures (1024 px PNG) + main.materials.json (v1.5)
TD=L+'art/terrains/';os.makedirs(TD,exist_ok=True)
SETS={'rockingham_grass':('Grass001','GRASS',3.0),'rockingham_lawn':('Grass006','GRASS',3.0),'rockingham_asphalt':('Asphalt015','ASPHALT',4.0),'rockingham_gravel':('Ground079S','ROCK',3.0)}
GR={'baseColor':('Color',True),'normal':('NormalDX',False),'roughness':('Roughness',False),'ao':('AmbientOcclusion',False),'height':('Displacement',False)}
mats={}
for nm,(sid,gm,sz) in SETS.items():
    e={"class":"TerrainMaterial","internalName":nm,"annotation":"NATURE","macroDistances":[0,10,100,3000],"detailDistances":[0,0,30,60],"macroDistAtten":[1,1],"detailDistAtten":[1,1]}
    if gm:e['groundmodelName']=gm
    for g,(suffix,srgb) in GR.items():
        src=f'tex_dl/{sid}/{sid}_1K-JPG_{suffix}.jpg'
        im=Image.open(src) if os.path.exists(src) else Image.new('L',(1024,1024),255 if g=='ao' else 128)      # some sets ship without AO / displacement
        im=im.convert('RGB' if g in('baseColor','normal') else 'L').resize((1024,1024),Image.LANCZOS)
        fn=f'{nm}_{g}.png';im.save(TD+fn)
        p='/levels/rockingham/art/terrains/'+fn
        e[f'{g}BaseTex']=p;e[f'{g}MacroTex']=p;e[f'{g}DetailTex']=p
        e[f'{g}BaseTexSize']=sz;e[f'{g}MacroTexSize']=40;e[f'{g}DetailTexSize']=1.5
        e[f'{g}MacroStrength']=[0.0,0.0] if g=='baseColor' else [0.0,0.1]
        e[f'{g}DetailStrength']=[0.0,0.0] if g=='baseColor' else [0.3,0.0]
    mats[nm]=e
mats['rockingham_TerrainMaterialTextureSet']={"class":"TerrainMaterialTextureSet","name":"rockingham_TerrainMaterialTextureSet","baseTexSize":[1024,1024],"macroTexSize":[1024,1024],"detailTexSize":[1024,1024]}
json.dump(mats,open(TD+'main.materials.json','w'),indent=1)
print('terrain textures',len(glob.glob(TD+'*.png')))
