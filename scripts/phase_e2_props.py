"""Phase E2: props. Pine forest instances from LiDAR canopy peaks, pine model, start/finish line decal. Run from data/."""
import numpy as np,json,csv,os,sys
from scipy.ndimage import map_coordinates
from PIL import Image
from matplotlib.path import Path
sys.path.insert(0,'../scripts')
FT=0.3048006096;N=4096;X0=-300-N/2;Y0=-N/2
L='../build/levels/rockingham/';SH=L+'art/shapes/';TX=L+'art/textures/'
Zt=np.load('../build/terrain4096_z.npy').astype('f8')
zt=lambda xm,ym:map_coordinates(Zt,[np.atleast_1d(ym)-Y0-.5,np.atleast_1d(xm)-X0-.5],order=1,mode='nearest')
# ---------------- loblolly-pine model (10 m tall, unit scale): tapered trunk, bare lower bole, whorls of drooping needle-spray cards (alpha textured)
from PIL import ImageDraw
def needle_texture(seed=3,W=512,H=256):
    r=np.random.default_rng(seed);S=2;im=Image.new('RGBA',(W*S,H*S),(52,86,38,0));d=ImageDraw.Draw(im)
    d.line([(0,H*S//2),(W*S,H*S//2)],fill=(70,52,34,255),width=5)               # branch stem (u runs along the branch)
    for x in np.linspace(20,W*S-60,28):                                         # twigs
        for sg in (-1,1):
            ang=np.radians(sg*r.uniform(35,70));L=r.uniform(.28,.5)*H*S*(1-0.5*x/(W*S))
            x1,y1=x+np.cos(ang)*L*1.1,H*S/2+np.sin(ang)*L;d.line([(x,H*S/2),(x1,y1)],fill=(78,58,36,255),width=3)
            for k in range(130):                                                 # needles along the twig
                t=r.uniform(.05,1);px,py=x+(x1-x)*t,H*S/2+(y1-H*S/2)*t;a2=ang+np.radians(r.uniform(-50,50))+(0 if r.random()<.5 else np.pi*0)
                l=r.uniform(34,66);c=int(r.uniform(-14,14));d.line([(px,py),(px+np.cos(a2)*l,py+np.sin(a2)*l)],fill=(58+c,98+c,40+c//2,255),width=3)
    from PIL import ImageFilter
    a_=im.split()[3].filter(ImageFilter.MaxFilter(5));im.putalpha(a_)                                  # fatten the needle clusters so the card reads as dense foliage
    im=im.resize((W,H),Image.LANCZOS);return im
def pine(seed,cols):
    r=np.random.default_rng(seed);Vb=[];Tb=[];Vn=[];Tn=[];UVn=[];UVb=[]
    seg=8
    for k in range(seg+1):            # seg+1 rings: the first ring is repeated so the bark UVs do not smear across the seam
        a=2*np.pi*(k%seg)/seg
        for z,rad in ((0,0.24),(1.5,0.17),(5,0.11),(10,0.025)):Vb.append([rad*np.cos(a),rad*np.sin(a),z]);UVb.append([k/seg*1.0,z/2.5])
    nz=4
    for k in range(seg):
        for j in range(nz-1):
            a0=k*nz+j;a1=(k+1)*nz+j;Tb+=[(a0,a1,a1+1),(a0,a1+1,a0+1)]
    z=r.uniform(3.4,4.3);zt=9.9
    while z<zt:
        f=(z-3.4)/(zt-3.4);crown=np.clip(np.sin(np.pi*min(f*1.15+0.05,1.0))**0.7,0.12,1)       # crown length profile
        nb=int(round(6.2-2.2*f+r.uniform(-.6,.6)));ph=r.uniform(0,2*np.pi)
        for b in range(nb):
            phi=ph+2*np.pi*b/nb+r.uniform(-.3,.3);Lb=(0.7+2.1*crown)*r.uniform(.8,1.2);droop=r.uniform(.25,.7)*(1-0.6*f)
            ca,sa=np.cos(phi),np.sin(phi);hw=0.55*Lb*0.5+0.15;hw*=1.5
            pts=[(0.05,z),(Lb*.55,z+0.12-droop*.35),(Lb,z-droop)]
            for orient in (0,1):                                               # flat card + crossed vertical card
                base=len(Vn);wv=np.array([-sa,ca,0]) if orient==0 else np.array([0,0,1.0])
                for si,(rr,zz) in enumerate(pts):
                    w=hw*(1.0 if si==0 else (0.95 if si==1 else 0.6))*(1.0 if orient==0 else 0.8)
                    for sg in (-1,1):
                        Vn.append(np.array([rr*ca,rr*sa,zz])+wv*w*sg);UVn.append([si/2.0,0.5+0.5*sg])
                for si in range(2):
                    i0=base+si*2;Tn+=[(i0,i0+2,i0+3),(i0,i0+3,i0+1)]
        z+=r.uniform(.55,.78)
    nb_=len(Vb);V=np.vstack([np.array(Vb),np.array(Vn)]);UV=np.vstack([np.array(UVb),np.array(UVn)])
    T={'rockingham_pine_bark':np.array(Tb),'rockingham_pine_needles':np.array(Tn)+nb_}
    return V,UV,T
needle_texture().save(TX+'rockingham_pine_needles.color.png')
import importlib.util
spec=importlib.util.spec_from_file_location('d3','../scripts/phase_d3_build.py')
# reuse the DAE writer without running the build: copy needed pieces
def write_dae(path,name,V,UV,T,cols):
    vn=np.zeros_like(V)
    for t in T.values():
        fn=np.cross(V[t[:,1]]-V[t[:,0]],V[t[:,2]]-V[t[:,0]])
        for k in range(3):np.add.at(vn,t[:,k],fn)
    l=np.linalg.norm(vn,axis=1,keepdims=True);l[l==0]=1;vn/=l
    f=lambda a:' '.join(f'{v:.4f}' for v in np.asarray(a).ravel());n=len(V);mats=list(T)
    lm=''.join(f'<material id="{m}-mat" name="{m}"><instance_effect url="#{m}-fx"/></material>' for m in mats)
    le=''.join(f'<effect id="{m}-fx"><profile_COMMON><technique sid="common"><phong><diffuse><color>{cols[m][0]} {cols[m][1]} {cols[m][2]} 1</color></diffuse></phong></technique></profile_COMMON></effect>' for m in mats)
    tr=''.join(f'<triangles material="{m}" count="{len(T[m])}"><input semantic="VERTEX" source="#{name}-vtx" offset="0"/><input semantic="NORMAL" source="#{name}-nrm" offset="0"/><input semantic="TEXCOORD" source="#{name}-uv" offset="0" set="0"/><p>{" ".join(map(str,T[m].ravel()))}</p></triangles>' for m in mats)
    im=''.join(f'<instance_material symbol="{m}" target="#{m}-mat"><bind_vertex_input semantic="UVMap" input_semantic="TEXCOORD" input_set="0"/></instance_material>' for m in mats)
    open(path,'w').write(f'''<?xml version="1.0" encoding="utf-8"?>
<COLLADA xmlns="http://www.collada.org/2005/11/COLLADASchema" version="1.4.1">
<asset><contributor><authoring_tool>rockingham-beamng scripts/phase_e2_props.py</authoring_tool></contributor><unit name="meter" meter="1"/><up_axis>Z_UP</up_axis></asset>
<library_materials>{lm}</library_materials><library_effects>{le}</library_effects>
<library_geometries><geometry id="{name}-mesh" name="{name}"><mesh>
<source id="{name}-pos"><float_array id="{name}-pos-a" count="{n*3}">{f(V)}</float_array><technique_common><accessor source="#{name}-pos-a" count="{n}" stride="3"><param name="X" type="float"/><param name="Y" type="float"/><param name="Z" type="float"/></accessor></technique_common></source>
<source id="{name}-nrm"><float_array id="{name}-nrm-a" count="{n*3}">{f(vn)}</float_array><technique_common><accessor source="#{name}-nrm-a" count="{n}" stride="3"><param name="X" type="float"/><param name="Y" type="float"/><param name="Z" type="float"/></accessor></technique_common></source>
<source id="{name}-uv"><float_array id="{name}-uv-a" count="{n*2}">{f(UV)}</float_array><technique_common><accessor source="#{name}-uv-a" count="{n}" stride="2"><param name="S" type="float"/><param name="T" type="float"/></accessor></technique_common></source>
<vertices id="{name}-vtx"><input semantic="POSITION" source="#{name}-pos"/></vertices>{tr}</mesh></geometry></library_geometries>
<library_visual_scenes><visual_scene id="Scene"><node id="{name}" name="{name}" type="NODE"><instance_geometry url="#{name}-mesh"><bind_material><technique_common>{im}</technique_common></bind_material></instance_geometry></node></visual_scene></library_visual_scenes>
<scene><instance_visual_scene url="#Scene"/></scene></COLLADA>''')
os.makedirs(L+'art/forest',exist_ok=True)
COLS={'rockingham_pine_bark':(0.28,0.2,0.14),'rockingham_pine_needles':(0.13,0.26,0.12)}
for nm_,sd in (('rockingham_pine',11),('rockingham_pine2',29)):
    V,UV,Ts=pine(sd,COLS);write_dae(L+f'art/forest/{nm_}.dae',nm_,V,UV,Ts,COLS);print(nm_,'tris',sum(len(t) for t in Ts.values()))
# ---------------- tree placement
tr=np.load('trees.npz');tx,ty,th=tr['x']*FT,tr['y']*FT,tr['h']*FT
keep=(tx>X0+20)&(tx<X0+N-20)&(ty>Y0+20)&(ty<Y0+N-20)
asph=np.array(Image.open(L+'mask_asphalt_4096.png'))[::-1]            # row0 -> south
om=np.load('oval_midline_profiles.npz');from scipy.spatial import cKDTree as KT;do_,_=KT(np.c_[om['X'],om['Y']]*FT).query(np.c_[tx,ty]);keep&=do_>28
B=json.load(open('buildings_v2.json'));
for b in B:keep&=~Path(np.array(b['hull'])*FT).contains_points(np.c_[tx,ty],radius=-6)
# keep trees off the road centrelines
roads=json.load(open(L+'roads.json'))
from scipy.spatial import cKDTree
pts=np.vstack([np.array(r)[:,:2] for r in roads if len(r)>1]);tree=cKDTree(pts)
dd,_=tree.query(np.c_[tx,ty]);keep&=dd>10
tx,ty,th=tx[keep],ty[keep],th[keep];tz=zt(tx,ty)-0.15
rng=np.random.default_rng(7);yaw=rng.uniform(0,2*np.pi,len(tx));scale=th/10.0
vr=rng.random(len(tx))<0.45
with open(L+'art/forest/rockingham.forest4.json','w') as f:
    for i in range(len(tx)):
        f.write(json.dumps({"type":"rockingham_pine2" if vr[i] else "rockingham_pine","pos":[round(float(tx[i]),2),round(float(ty[i]),2),round(float(tz[i]),2)],"rotQuat":[0,0,round(float(np.sin(yaw[i]/2)),4),round(float(np.cos(yaw[i]/2)),4)],"scale":round(float(scale[i]),3)})+'\n')
print('trees placed',len(tx),'of',len(tr['x']),'| tree height m',np.percentile(th,[5,50,95]).round(1))
# ---------------- start/finish line on the frontstretch, in front of the main stand centre
p=np.load('oval_midline_profiles.npz');X,Y,nx,ny,pr=p['X'],p['Y'],p['nx'],p['ny'],p['prof'];n=len(X)
r=list(csv.DictReader(open('oval_banking_table.csv')));po=np.array([float(a['planar_outer_ft']) for a in r]);pi=np.array([float(a['planar_inner_ft']) for a in r])
cand=np.nonzero(Y>300)[0];s0=cand[np.argmin(np.abs(X[cand]-(-177)))]
ds=np.linspace(po[s0]+1,pi[s0]-1,24);rows=[]
V=[];UVl=[];T=[];k=0
for si in range(s0-0,s0+2):      # one 2 ft cell (0.6 m) wide strip, two rows give 1.2 m
    pass
S=[s0-1,s0,s0+1,s0+2]
for ii,si in enumerate(S):
    for dj,d in enumerate(ds):
        di=np.clip(d+70,0,139.99);i0=int(di);f=di-i0;z=(pr[si,i0]*(1-f)+pr[si,i0+1]*f)*FT+0.03
        V.append([(X[si]+nx[si]*d)*FT,(Y[si]+ny[si]*d)*FT,z]);UVl.append([dj/len(ds)*(len(ds)-1)/2.0,ii/(len(S)-1)])
V=np.array(V);UVl=np.array(UVl);m=len(ds)
for ii in range(len(S)-1):
    for dj in range(m-1):
        a=ii*m+dj;b=a+1;c=a+m+1;d_=a+m;T+=[(a,b,c),(a,c,d_)]
T=np.array(T)
if np.cross(V[T[0,1]]-V[T[0,0]],V[T[0,2]]-V[T[0,0]])[2]<0:T=T[:,[0,2,1]]
write_dae(SH+'rockingham_startline.dae','rockingham_startline',V,UVl,{'rockingham_startline':T},{'rockingham_startline':(0.9,0.9,0.9)})
img=np.zeros((64,512,3),np.uint8)+255
for cx in range(16):
    for cy in range(2):
        if (cx+cy)%2==0:img[cy*32:(cy+1)*32,cx*32:(cx+1)*32]=20
Image.fromarray(img).save(TX+'rockingham_startline_Color.png')
print('start line at station',s0*2,'x,y ft',round(X[s0]),round(Y[s0]),'width ft',round(float(pi[s0]-po[s0]),1))
