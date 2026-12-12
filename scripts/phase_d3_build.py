"""Phase D3: walls, catch fence, pit walls, dragway walls, buildings and grandstands -> COLLADA. Run from data/."""
import numpy as np,json,csv,os
from scipy.ndimage import map_coordinates,median_filter,gaussian_filter1d
from matplotlib.path import Path
FT=0.3048006096;N=4096;X0=-300-N/2;Y0=-N/2
OUT='../build/art_src/'
Zt=np.load('../build/terrain4096_z.npy').astype('f8')
zt=lambda xm,ym:map_coordinates(Zt,[np.atleast_1d(ym)-Y0-.5,np.atleast_1d(xm)-X0-.5],order=1,mode="nearest")
MATS={'rockingham_concrete':(0.62,0.62,0.60),'rockingham_fence':(0.45,0.47,0.5),'rockingham_building_wall':(0.78,0.76,0.70),
      'rockingham_roof':(0.55,0.56,0.58),'rockingham_grandstand':(0.50,0.52,0.56),'rockingham_fence_post':(0.35,0.36,0.38)}
class Mesh:
    def __init__(s):s.v=[];s.uv=[];s.t={m:[] for m in MATS};s.n=0
    def add(s,mat,V,UV,T):
        V=np.asarray(V,float);s.v.append(V);s.uv.append(np.asarray(UV,float));s.t[mat].append(np.asarray(T,int)+s.n);s.n+=len(V)
    def arrays(s):
        V=np.vstack(s.v);UV=np.vstack(s.uv);T={m:(np.vstack(a) if a else np.zeros((0,3),int)) for m,a in s.t.items()};return V,UV,T
def normals(V,T):
    vn=np.zeros_like(V)
    for t in T.values():
        if len(t)==0:continue
        fn=np.cross(V[t[:,1]]-V[t[:,0]],V[t[:,2]]-V[t[:,0]])
        for k in range(3):np.add.at(vn,t[:,k],fn)
    l=np.linalg.norm(vn,axis=1,keepdims=True);l[l==0]=1;return vn/l
def write_dae(path,name,V,UV,T,onlymat=None):
    vn=normals(V,T);f=lambda a:' '.join(f'{v:.4f}' for v in np.asarray(a).ravel());n=len(V)
    mats=[m for m in T if len(T[m])>0 and (onlymat is None or m in onlymat)]
    lm=''.join(f'<material id="{m}-mat" name="{m}"><instance_effect url="#{m}-fx"/></material>' for m in mats)
    le=''.join(f'<effect id="{m}-fx"><profile_COMMON><technique sid="common"><phong><diffuse><color>{MATS[m][0]} {MATS[m][1]} {MATS[m][2]} 1</color></diffuse></phong></technique></profile_COMMON></effect>' for m in mats)
    tr=''.join(f'<triangles material="{m}" count="{len(T[m])}"><input semantic="VERTEX" source="#{name}-vtx" offset="0"/><input semantic="NORMAL" source="#{name}-nrm" offset="0"/><input semantic="TEXCOORD" source="#{name}-uv" offset="0" set="0"/><p>{" ".join(map(str,T[m].ravel()))}</p></triangles>' for m in mats)
    im=''.join(f'<instance_material symbol="{m}" target="#{m}-mat"><bind_vertex_input semantic="UVMap" input_semantic="TEXCOORD" input_set="0"/></instance_material>' for m in mats)
    open(path,'w').write(f'''<?xml version="1.0" encoding="utf-8"?>
<COLLADA xmlns="http://www.collada.org/2005/11/COLLADASchema" version="1.4.1">
<asset><contributor><authoring_tool>rockingham-beamng scripts/phase_d3_build.py</authoring_tool></contributor><unit name="meter" meter="1"/><up_axis>Z_UP</up_axis></asset>
<library_materials>{lm}</library_materials><library_effects>{le}</library_effects>
<library_geometries><geometry id="{name}-mesh" name="{name}"><mesh>
<source id="{name}-pos"><float_array id="{name}-pos-a" count="{n*3}">{f(V)}</float_array><technique_common><accessor source="#{name}-pos-a" count="{n}" stride="3"><param name="X" type="float"/><param name="Y" type="float"/><param name="Z" type="float"/></accessor></technique_common></source>
<source id="{name}-nrm"><float_array id="{name}-nrm-a" count="{n*3}">{f(vn)}</float_array><technique_common><accessor source="#{name}-nrm-a" count="{n}" stride="3"><param name="X" type="float"/><param name="Y" type="float"/><param name="Z" type="float"/></accessor></technique_common></source>
<source id="{name}-uv"><float_array id="{name}-uv-a" count="{n*2}">{f(UV)}</float_array><technique_common><accessor source="#{name}-uv-a" count="{n}" stride="2"><param name="S" type="float"/><param name="T" type="float"/></accessor></technique_common></source>
<vertices id="{name}-vtx"><input semantic="POSITION" source="#{name}-pos"/></vertices>{tr}</mesh></geometry></library_geometries>
<library_visual_scenes><visual_scene id="Scene"><node id="{name}" name="{name}" type="NODE"><instance_geometry url="#{name}-mesh"><bind_material><technique_common>{im}</technique_common></bind_material></instance_geometry></node></visual_scene></library_visual_scenes>
<scene><instance_visual_scene url="#Scene"/></scene></COLLADA>''')
def wall_run(M,xy,zs,h,thick,mat='rockingham_concrete',bury=0.25,closed=False):
    """extrude a rectangular wall along polyline xy (m) whose surface z is zs (m); height h above zs."""
    xy=np.asarray(xy,float);zs=np.asarray(zs,float);n=len(xy)
    if n<2:return
    t=np.gradient(xy,axis=0);t/=np.linalg.norm(t,axis=1,keepdims=True)+1e-9;nl=np.c_[-t[:,1],t[:,0]]
    s=np.r_[0,np.cumsum(np.hypot(*np.diff(xy,axis=0).T))]
    L=xy+nl*thick/2;R=xy-nl*thick/2;zb=zs-bury;zt_=zs+h
    V=[];UV=[]
    def P(p,z):return np.c_[p,z]
    # rings: 0 L-bottom,1 L-top,2 R-top,3 R-bottom (per station), separate verts per face for hard edges
    for a,b,za,zb_ in [(L,L,zb,zt_),(L,R,zt_,zt_),(R,R,zt_,zb),(R,L,zb,zb)]:
        pass
    faces=[('Lside',L,zb,L,zt_),('top',L,zt_,R,zt_),('Rside',R,zt_,R,zb)]
    for k,(nm,A,za,B,zb2) in enumerate(faces):
        v0=P(A,za);v1=P(B,zb2);V.append(np.vstack([v0,v1]))
        u=s/3.0;vv=(h+bury)/1.5 if nm!='top' else thick/1.5
        UV.append(np.vstack([np.c_[u,np.zeros(n)],np.c_[u,np.full(n,vv)]]))
    off=0;T=[]
    for k,(nm,*_) in enumerate(faces):
        for i in range(n-1):
            a,b,c,d=off+i,off+i+1,off+n+i+1,off+n+i
            T+=[(a,c,b),(a,d,c)]
        off+=2*n
    T=np.array(T);V=np.vstack(V);UV=np.vstack(UV)
    # end caps
    for end in (0,n-1):
        c=[off*0+0]
    M.add(mat,V,UV,T)
def box_at(M,mat,cx,cy,z0,z1,w,yaw):
    c,s_=np.cos(yaw),np.sin(yaw);h=w/2;V=[];
    for dz in (z0,z1):
        for ox,oy in ((-h,-h),(h,-h),(h,h),(-h,h)):V.append([cx+ox*c-oy*s_,cy+ox*s_+oy*c,dz])
    T=[(0,2,1),(0,3,2),(4,5,6),(4,6,7)]
    for k in range(4):
        a,b_=k,(k+1)%4;T+=[(a,b_,4+b_),(a,4+b_,4+a)]
    M.add(mat,np.array(V),np.zeros((8,2)),np.array(T))
def fence_run(M,xy,zbase,h,mat='rockingham_fence',post_every=3.0):
    """catch fence: two single-sided chain-link sheets back to back (so it shows from both sides whatever the material flags do),
    steel posts every ~3 m and a top rail"""
    xy=np.asarray(xy,float);zbase=np.asarray(zbase,float);n=len(xy)
    if n<2:return
    t=np.gradient(xy,axis=0);t/=np.linalg.norm(t,axis=1,keepdims=True)+1e-9;nl=np.c_[-t[:,1],t[:,0]]
    s=np.r_[0,np.cumsum(np.hypot(*np.diff(xy,axis=0).T))]
    for sg in (1,-1):
        P=xy+nl*0.012*sg
        V=np.vstack([np.c_[P,zbase],np.c_[P,zbase+h]]);UV=np.vstack([np.c_[s/1.5,np.zeros(n)],np.c_[s/1.5,np.full(n,h/1.5)]])
        T=[]
        for i in range(n-1):
            a,b,c,d=i,i+1,n+i+1,n+i;T+=[(a,c,b),(a,d,c)] if sg==1 else [(a,b,c),(a,c,d)]      # (a,b,c) faces -nl, so sg=+1 needs the flipped order
        T=np.array(T)
        M.add(mat,V,UV,T)
    k=np.arange(0,s[-1],post_every)
    px=np.interp(k,s,xy[:,0]);py=np.interp(k,s,xy[:,1]);pz=np.interp(k,s,zbase);yaw=np.arctan2(np.interp(k,s,t[:,1]),np.interp(k,s,t[:,0]))
    for i in range(len(k)):box_at(M,'rockingham_fence_post',px[i],py[i],pz[i]-0.1,pz[i]+h+0.15,0.14,yaw[i])
    wall_run(M,xy,zbase+h-0.06,0.1,0.10,'rockingham_fence_post',bury=0.0)
# ------------------------------------------------------------ oval rings
p=np.load('oval_midline_profiles.npz');wr=np.load('wall_rings.npz')
X,Y,nx,ny,pr=p['X'],p['Y'],p['nx'],p['ny'],p['prof'];n=len(X)
def interp_gaps(dw,maxgap):
    dw=dw.copy();ok=np.isfinite(dw);idx=np.arange(n)
    # circular interpolation, only gaps <= maxgap stations
    good=np.nonzero(ok)[0]
    if len(good)==0:return dw
    ext=np.r_[good-n,good,good+n];vals=np.r_[dw[good],dw[good],dw[good]]
    fill=np.interp(idx,ext,vals)
    gap=np.zeros(n,int);run=0;start=None
    # compute gap length for each missing sample
    miss=~ok;i=0
    while i<n:
        if miss[i]:
            j=i
            while j<n and miss[j]:j+=1
            gap[i:j]=j-i;i=j
        else:i+=1
    out=np.where(ok,dw,np.where(gap<=maxgap,fill,np.nan));return out
# ---- gaps in walls where drivable access roads cross them (pit entrance / exit)
from scipy.spatial import cKDTree
_L='../build/levels/rockingham/';_r=json.load(open(_L+'roads.json'));_m=json.load(open(_L+'roads_meta.json'))
_cut=[]
_pc=np.load('../build/pit_connectors.npz')      # planned entry/exit (phase_b3): the wall is only opened where these meet the track (first / last 45 m), not along the parallel run
for _n,_end in (('pit_entrance',0),('pit_exit',-1)):
    _xy=_pc[_n+'_xy'];_s=np.r_[0,np.cumsum(np.hypot(*np.diff(_xy,axis=0).T))]
    _m_=(_s<45) if _end==0 else (_s>_s[-1]-45)
    _xy=_xy[_m_];_cut.append((np.concatenate([np.linspace(u,v,40) for u,v in zip(_xy[:-1],_xy[1:])]),_pc[_n+'_w'].max()/2+3.0))
# every road that meets the oval's inner edge (infield course ends, links) also opens the inner wall so the infield is reachable from the track
_Mv=np.load('../build/oval_mesh_data.npz')['V'];_ie=cKDTree(_Mv[:,-1,:2]);_nj=0
for _a,_b in zip(_r,_m):
    if _b['name'].startswith(('pit_','oval_ai')) or _b['surface']=='dirt' or len(_a)<2:continue
    _P=np.array([n[:2] for n in _a],float);_W=np.array([n[3] for n in _a],float)
    for _e in (0,-1):
        _d=_ie.query(_P[_e])[0]
        if _d<3.0:
            _q=_ie.query(_P[_e])[1];_c=np.array([_P[_e],_Mv[_q,-1,:2]]);_cut.append((np.concatenate([np.linspace(_c[0],_c[1],12)]),_W[_e]/2+5.0));_nj+=1
print('inner-wall openings for infield / link roads:',_nj)
_trees=[(cKDTree(c),w) for c,w in _cut]
def keep_segments(xy):
    """yield index slices of xy (metres) that are not within a pit access-road corridor"""
    k=np.ones(len(xy),bool)
    for t,w in _trees:k&=t.query(xy)[0]>w
    i=0;out=[]
    while i<len(k):
        if k[i]:
            j=i
            while j<len(k) and k[j]:j+=1
            if j-i>=3:out.append(slice(i,j))
            i=j
        else:i+=1
    if (~k).any():print('  wall gap: removed',int((~k).sum()),'of',len(k),'stations')
    return out
walls_m=Mesh();fence_m=Mesh();info={}
_M=np.load('../build/oval_mesh_data.npz');_V=_M['V'];_S=len(_V)
for name,col,sgn,h_ft,fence in [('oval_outer_wall',0,1,3.3,True),('oval_inner_wall',-1,-1,3.3,False)]:
    # wall centre-line = the smoothed edge column of the oval mesh itself (shifted 0.25 m onto the surface), z = mesh z
    e=_V[:,col,:].copy();inn=_V[:,-1 if col==0 else 0,:2]-e[:,:2];inn/=np.linalg.norm(inn,axis=1,keepdims=True)
    xy=e[:,:2]+inn*0.25;zs=gaussian_filter1d(e[:,2],6,mode='wrap')
    xy=np.c_[gaussian_filter1d(xy[:,0],4,mode='wrap'),gaussian_filter1d(xy[:,1],4,mode='wrap')]
    xy=np.vstack([xy,xy[:1]]);zs=np.r_[zs,zs[:1]]
    inn2=np.vstack([inn,inn[:1]]);zter=np.minimum.reduce([zt(*(xy+k*inn2).T) for k in (-0.6,0.0,0.6)])
    bury=np.clip(zs-zter+0.3,0.25,1.3)      # reach down to the ground on both sides (capped: the tunnels pass under the outer edge)
    for sl_ in keep_segments(xy):
        wall_run(walls_m,xy[sl_],zs[sl_],h_ft*FT,0.30,bury=bury[sl_])
        if fence:fence_run(fence_m,xy[sl_],zs[sl_]+h_ft*FT,(14.0-h_ft)*FT)
    info[name]=dict(stations=_S)
# ------------------------------------------------------------ pit walls (imagery) and dragway walls (LiDAR fits)
def line_wall(name,pts_ft,h_ft,th=0.3):
    pts=np.asarray(pts_ft,float)*FT;seg=np.r_[0,np.cumsum(np.hypot(*np.diff(pts,axis=0).T))];k=np.linspace(0,seg[-1],max(int(seg[-1]/(2.0)),3))
    xy=np.c_[np.interp(k,seg,pts[:,0]),np.interp(k,seg,pts[:,1])];zs=zt(xy[:,0],xy[:,1])
    for sl_ in keep_segments(xy):wall_run(walls_m,xy[sl_],zs[sl_],h_ft*FT,th)
    info[name]=dict(length_ft=float(seg[-1]/FT))
# pit walls follow the actual pit lane / stall apron geometry (offset polylines), not straight imagery fits
_byn={_b['name']:np.array([n[:2] for n in _a],float) for _a,_b in zip(_r,_m)}
_byw={_b['name']:np.mean([n[3] for n in _a]) for _a,_b in zip(_r,_m)}
def _offs(P,off):
    t=np.gradient(P,axis=0);t/=np.linalg.norm(t,axis=1,keepdims=True)+1e-9;return P+np.c_[-t[:,1],t[:,0]]*off
def pit_wall(name,P,side_pts,off,h_ft=3.3,trim=0.0):
    seg=np.r_[0,np.cumsum(np.hypot(*np.diff(P,axis=0).T))];k=np.arange(trim,seg[-1]-trim+0.01,2.0)
    C=np.c_[np.interp(k,seg,P[:,0]),np.interp(k,seg,P[:,1])];C=np.c_[gaussian_filter1d(C[:,0],2,mode='nearest'),gaussian_filter1d(C[:,1],2,mode='nearest')]
    xy=_offs(C,off);zs=zt(xy[:,0],xy[:,1]);zs=gaussian_filter1d(zs,2,mode='nearest')
    for sl_ in keep_segments(xy):wall_run(walls_m,xy[sl_],zs[sl_]+0.05,h_ft*FT,0.3,bury=0.4)
    info[name]=dict(length_m=float(seg[-1]))
if 'pit_road_lane' in _byn and 'pit_stall_apron' in _byn:
    Lp=_byn['pit_road_lane'];Ap=_byn['pit_stall_apron'];ie=_Mv[:,-1,:2]
    # side of the lane that faces the oval inner edge
    mid=Lp[len(Lp)//2];nrm=_offs(Lp,1.0)[len(Lp)//2]-Lp[len(Lp)//2];tr=ie[_ie.query(mid)[1]]-mid;sg=1.0 if np.dot(nrm,tr)>0 else -1.0
    pit_wall('pit_wall_track_side',Lp,None,sg*(_byw['pit_road_lane']/2+0.4),trim=0.0)
    pit_wall('pit_wall_infield_side',Ap,None,-sg*(_byw['pit_stall_apron']/2+0.4),trim=0.0)
line_wall('dragway_wall_south',[(x,1717.6+0.01263*(x+3900)) for x in np.linspace(-3950,-650,80)],3.0)
line_wall('dragway_wall_north',[(x,1795.8+0.00977*(x+3900)) for x in np.linspace(-3950,-650,80)],3.0)
bm=Mesh()  # buildings are produced by phase_h2_buildings.py
# ------------------------------------------------------------ write
os.makedirs(OUT,exist_ok=True)
Vw,UVw,Tw=walls_m.arrays();write_dae(OUT+'rockingham_walls.dae','rockingham_walls',Vw,UVw,Tw)
write_dae(OUT+'rockingham_walls_collision.dae','Colmesh-1',Vw,UVw,Tw)
Vf,UVf,Tf=fence_m.arrays();write_dae(OUT+'rockingham_fence.dae','rockingham_fence',Vf,UVf,Tf)
# fence collision merged with wall collision: separate file so game can toggle
write_dae(OUT+'rockingham_fence_collision.dae','Colmesh-1',Vf,UVf,Tf)
Vb=np.zeros((0,3));Tb={}
print('walls verts',len(Vw),'tris',sum(len(t) for t in Tw.values()),'| fence tris',sum(len(t) for t in Tf.values()),'| buildings: see phase_h2')
json.dump(info,open('../build/phase_d_info.json','w'),indent=1)
print({k:v for k,v in info.items() if not k.startswith('building')})
