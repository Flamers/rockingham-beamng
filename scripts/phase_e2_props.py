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
def needle_texture(seed=3,W=256,H=256):
    """a bottle-brush spray of pine needles radiating from the lower centre (RGBA, alpha = needles): used on small crossed tuft cards"""
    r=np.random.default_rng(seed);S=3;im=Image.new('RGBA',(W*S,H*S),(52,86,38,0));d=ImageDraw.Draw(im)
    cx,cy=W*S*0.5,H*S*0.62
    for k in range(10):                                                      # short twigs the needles sit on
        a=np.radians(r.uniform(-75,75)-90);l=r.uniform(.12,.3)*H*S;d.line([(cx,cy),(cx+np.cos(a)*l,cy+np.sin(a)*l)],fill=(74,54,34,255),width=5)
    for k in range(560):
        a=np.radians(r.normal(-90,62));rr=r.uniform(0.0,0.3)*H*S;bx,by=cx+np.cos(a)*rr,cy+np.sin(a)*rr
        a2=a+np.radians(r.uniform(-18,18));l=r.uniform(.17,.4)*H*S*(1.0-0.25*abs(np.cos(a)))
        c=int(r.uniform(-16,16));col=(54+c,96+c,38+c//2,255)
        d.line([(bx,by),(bx+np.cos(a2)*l,by+np.sin(a2)*l)],fill=col,width=4)
    from PIL import ImageFilter
    a_=im.split()[3].filter(ImageFilter.MaxFilter(3));im.putalpha(a_)
    return im.resize((W,H),Image.LANCZOS)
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
    # crown: ~26 irregular branches in the top 60 %, each carrying 2-3 needle tufts (3 crossed cards each)
    def tuft(c,sz,yaw):
        ca,sa=np.cos(yaw),np.sin(yaw);u=np.array([ca,sa,0.0]);w=np.array([-sa,ca,0.0]);zz=np.array([0,0,1.0])
        for (A,B_,o) in ((u,zz,0.0),(w,zz,0.0),((u+w)/1.4142,zz,0.0)):         # two vertical cards + one near-horizontal card
            base=len(Vn)
            for (uu,vv) in ((-1,0),(1,0),(1,1),(-1,1)):
                Vn.append(c+A*uu*sz*0.5+B_*(vv*sz*0.75-0.1*sz)+zz*o*sz*(vv-0.5)*0);UVn.append([(uu+1)/2,vv])
            Tn.extend([(base,base+1,base+2),(base,base+2,base+3)])
    nbr=24
    for b in range(nbr):
        f=r.beta(1.6,1.0);z=3.6+f*6.3;crown=np.clip(np.sin(np.pi*min(f*1.1+0.04,1.0))**0.8,0.15,1)
        phi=r.uniform(0,2*np.pi);Lb=(0.7+2.2*crown)*r.uniform(.75,1.15);droop=r.uniform(.1,.55)*(1-0.5*f)
        ca,sa=np.cos(phi),np.sin(phi);nt=3 if Lb>1.6 else 2
        for q in range(nt):
            t=(q+1)/nt;rr=0.05+Lb*t;zz_=z-droop*t*t+r.uniform(-.12,.12)
            tuft(np.array([rr*ca,rr*sa,zz_]),r.uniform(1.5,2.3)*(0.7+0.5*crown),r.uniform(0,np.pi))
    tuft(np.array([0,0,9.7]),1.3,r.uniform(0,np.pi));tuft(np.array([0,0,9.1]),1.8,r.uniform(0,np.pi))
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
