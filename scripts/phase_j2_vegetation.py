"""Phase J2: ground vegetation (leafy shrubs + grass tufts) as forest items, alpha-cut cards. Run from data/ after phase_g1 (needs build/terrain_labels.npy), before phase_g2."""
import numpy as np,json,os,importlib.util as _u
from PIL import Image,ImageDraw
from scipy.spatial import cKDTree
from scipy.ndimage import map_coordinates
from matplotlib.path import Path
src=open('../scripts/phase_d3_build.py').read();exec(src[:src.index('def wall_run')])      # Mesh, write_dae, MATS, Zt
for k,c in (('rockingham_shrub',(0.2,0.35,0.15)),('rockingham_tuft',(0.4,0.5,0.2))):MATS[k]=c
FT=0.3048006096;N=4096;X0=-2348.0;Y0=-2048.0
L='../build/levels/rockingham/';TX=L+'art/textures/';FO=L+'art/forest/'
rng=np.random.default_rng(21)
# ---------------------------------------------------------------- textures (RGBA; alpha becomes the opacityMap in phase_g2)
def leaf_tex(W=256,seed=1):
    r=np.random.default_rng(seed);S=2;im=Image.new('RGBA',(W*S,W*S),(60,100,40,0));d=ImageDraw.Draw(im)
    for _ in range(46):
        cx,cy=r.uniform(.12,.88,2)*W*S;a=r.uniform(0,np.pi);l=r.uniform(.07,.14)*W*S;w=l*r.uniform(.35,.5)
        c=int(r.uniform(-22,22));col=(58+c,104+c,38+c//2,255)
        pts=[(cx+np.cos(a)*l*t-np.sin(a)*w*np.sin(np.pi*t)*s_,cy+np.sin(a)*l*t+np.cos(a)*w*np.sin(np.pi*t)*s_) for s_ in (1,-1) for t in (np.linspace(0,1,8) if s_==1 else np.linspace(1,0,8))]
        d.polygon(pts,fill=col)
        d.line([(cx,cy),(cx+np.cos(a)*l,cy+np.sin(a)*l)],fill=(40+c,70+c,28,255),width=2)
    return im.resize((W,W),Image.LANCZOS)
def tuft_tex(W=256,H=256,seed=2):
    r=np.random.default_rng(seed);S=2;im=Image.new('RGBA',(W*S,H*S),(90,110,50,0));d=ImageDraw.Draw(im)
    for _ in range(70):
        x0=r.uniform(.1,.9)*W*S;h=r.uniform(.45,.97)*H*S;bend=r.uniform(-.18,.18)*W*S;w=r.uniform(.012,.028)*W*S
        c=int(r.uniform(-20,20));y0=H*S;col=(96+c+int(r.uniform(0,30)),128+c,52+c//2,255)
        d.polygon([(x0-w,y0),(x0+w,y0),(x0+bend,y0-h)],fill=col)
    return im.resize((W,H),Image.LANCZOS)
leaf_tex().save(TX+'rockingham_shrub.color.png');tuft_tex().save(TX+'rockingham_tuft.color.png')
# ---------------------------------------------------------------- models (z up, ~1 m scale; instanced with a scale)
def cards_shrub(seed):
    r=np.random.default_rng(seed);V=[];UV=[];T=[]
    for i in range(11):
        yaw=r.uniform(0,2*np.pi);tilt=r.uniform(.25,1.2);wd=r.uniform(.45,.75);hh=r.uniform(.5,.8);off=r.uniform(0,.22);z0=r.uniform(0,.45)
        ca,sa=np.cos(yaw),np.sin(yaw);up=np.array([-sa*np.sin(tilt)*-1,ca*np.sin(tilt)*-1,np.cos(tilt)]);side=np.array([-sa,ca,0.0])
        base=np.array([ca*off,sa*off,z0]);b=len(V)
        for (u,v) in ((0,0),(1,0),(1,1),(0,1)):V.append(base+side*(u-.5)*wd*2+np.array([ca,sa,0])*0+up*v*hh*1.4);UV.append([u,v])
        T+=[(b,b+1,b+2),(b,b+2,b+3)]
    return np.array(V),np.array(UV),{'rockingham_shrub':np.array(T)}
def cards_tuft(seed):
    r=np.random.default_rng(seed);V=[];UV=[];T=[]
    for i in range(4):
        yaw=np.pi*i/4+r.uniform(-.2,.2);ca,sa=np.cos(yaw),np.sin(yaw);b=len(V)
        for (u,v) in ((0,0),(1,0),(1,1),(0,1)):V.append([ca*(u-.5)*.9,sa*(u-.5)*.9,v*.55]);UV.append([u,v])
        T+=[(b,b+1,b+2),(b,b+2,b+3)]
    return np.array(V),np.array(UV),{'rockingham_tuft':np.array(T)}
MODELS={'rockingham_shrub':cards_shrub(5),'rockingham_shrub2':cards_shrub(17),'rockingham_tuft':cards_tuft(3)}
mat_of={'rockingham_shrub':'rockingham_shrub','rockingham_shrub2':'rockingham_shrub','rockingham_tuft':'rockingham_tuft'}
for nm,(V,UV,T) in MODELS.items():
    write_dae(FO+nm+'.dae',nm,V,UV,{mat_of[nm]:T[mat_of[nm]]})
# ---------------------------------------------------------------- placement
lab=np.load('../build/terrain_labels.npy')                       # row 0 = south: 0 dark grass (vegetated) 1 lawn 2 asphalt 3 gravel
Zt=np.load('../build/terrain4096_z.npy').astype('f8')
zs=lambda x,y:map_coordinates(Zt,[np.asarray(y)-Y0-.5,np.asarray(x)-X0-.5],order=1,mode='nearest')
lb=lambda x,y:lab[np.clip((np.asarray(y)-Y0).astype(int),0,N-1),np.clip((np.asarray(x)-X0).astype(int),0,N-1)]
# exclusion geometry: roads (+shoulder), the oval band + walls, buildings, tunnels
_L2='../build/levels/rockingham/';roads=json.load(open(_L2+'roads.json'));meta=json.load(open(_L2+'roads_meta.json'))
rp=[];rw=[]
for r_,m_ in zip(roads,meta):
    P=np.array([n[:2] for n in r_]);seg=np.r_[0,np.cumsum(np.hypot(*np.diff(P,axis=0).T))];k=np.arange(0,seg[-1]+1e-6,2.0)
    rp.append(np.c_[np.interp(k,seg,P[:,0]),np.interp(k,seg,P[:,1])]);rw+= [m_['width_m']/2+3.0]*len(k)
rp=np.vstack(rp);rw=np.array(rw);rkd=cKDTree(rp)
V=np.load('../build/oval_mesh_data.npz')['V'];okd=cKDTree(V.reshape(-1,3)[::4,:2])
spec=_u.spec_from_file_location('infra_plan','../scripts/infra_plan.py');IP=_u.module_from_spec(spec);spec.loader.exec_module(IP)
tp=[]
for _,a,b in IP.TUNNELS:
    A=np.array(a)*FT;B=np.array(b)*FT;tp.append(A+np.outer(np.linspace(-.3,1.3,60),B-A))
tkd=cKDTree(np.vstack(tp))
Bj=json.load(open('buildings_v2.json'));bpaths=[Path(np.array(b['hull'])*FT) for b in Bj]
def allowed(x,y):
    ok=np.isin(lb(x,y),(0,1));P=np.c_[x,y]
    d,i=rkd.query(P);ok&=d>rw[i]
    ok&=okd.query(P)[0]>14.0;ok&=tkd.query(P)[0]>14.0
    for bp in bpaths:ok&=~bp.contains_points(P,radius=-6)
    return ok
tr=np.load('trees.npz');tx,ty=tr['x']*FT,tr['y']*FT
inside=(tx>X0+20)&(tx<X0+N-20)&(ty>Y0+20)&(ty<Y0+N-20);tx,ty=tx[inside],ty[inside]
items=[]
# shrubs: understory around the trees, in loose clumps
a=rng.integers(0,len(tx),26000);rr=rng.uniform(1.8,9.0,len(a));th=rng.uniform(0,2*np.pi,len(a))
sx,sy=tx[a]+rr*np.cos(th),ty[a]+rr*np.sin(th);ok=allowed(sx,sy);sx,sy=sx[ok][:14000],sy[ok][:14000]
for x,y in zip(sx,sy):items.append(('rockingham_shrub2' if rng.random()<.5 else 'rockingham_shrub',x,y,rng.uniform(.8,1.7)))
# grass tufts: patches of ~50 on lawn / grass, within ~1.7 km of the oval
cen=np.array([0.0,0.0]);pc=[]
while len(pc)<1000:
    p=rng.uniform(-1700,1700,2)
    if np.hypot(*p)<1700 and lb(*p) in (0,1):pc.append(p)
for p in pc:
    n=int(rng.integers(30,70));rr=rng.uniform(1,14,n)**1.0;th=rng.uniform(0,2*np.pi,n);x=p[0]+rr*np.cos(th);y=p[1]+rr*np.sin(th);ok=allowed(x,y)
    for xx,yy in zip(x[ok],y[ok]):items.append(('rockingham_tuft',xx,yy,rng.uniform(.8,1.6)))
yaw=rng.uniform(0,2*np.pi,len(items))
with open(FO+'rockingham_veg.forest4.json','w') as f:
    for i,(t,x,y,s_) in enumerate(items):
        z=float(zs(np.array([x]),np.array([y]))[0])-0.03
        f.write(json.dumps({"type":t,"pos":[round(float(x),2),round(float(y),2),round(z,2)],"rotQuat":[0,0,round(float(np.sin(yaw[i]/2)),4),round(float(np.cos(yaw[i]/2)),4)],"scale":round(float(s_),3)})+'\n')
from collections import Counter
print('vegetation items',Counter(t for t,*_ in items))
