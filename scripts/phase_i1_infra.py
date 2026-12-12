"""Phase I1: road ribbons (+skirts), lane lines, oval lines, tunnels -> COLLADA. Run from data/ (after phase_b3)."""
import numpy as np,importlib.util as _u,json
from scipy.ndimage import gaussian_filter1d
from scipy.spatial import cKDTree
src=open('../scripts/phase_d3_build.py').read();exec(src[:src.index('def wall_run')])      # Mesh, write_dae, MATS
for k,c in (('rockingham_asphalt',(0.2,0.2,0.21)),('rockingham_asphalt_old',(0.25,0.25,0.26)),('rockingham_dirt_road',(0.5,0.45,0.35)),('rockingham_cap',(0.25,0.4,0.2)),
            ('rockingham_line_white',(0.92,0.92,0.9)),('rockingham_line_yellow',(0.9,0.68,0.05))):MATS[k]=c
_sp=_u.spec_from_file_location('infra_plan','../scripts/infra_plan.py');IP=_u.module_from_spec(_sp);_sp.loader.exec_module(IP)
FTm=0.3048006096
Zo=np.load('../build/terrain4096_z_orig.npy').astype('f8');Zf=np.load('../build/terrain4096_z.npy').astype('f8')
OV=np.load('../build/oval_mesh_data.npz');V=OV['V'];SRC='../build/art_src/'
def newmesh():
    m=Mesh()
    for k in MATS:m.t.setdefault(k,[])
    return m
GROUPS=['oval_none','track_infield','track_short','track_drag','track_pit','roads_asphalt','roads_dirt','verges']
GM={g:newmesh() for g in GROUPS};M2=newmesh();ML=newmesh()
GMAT={'track_infield':'rockingham_asphalt','track_short':'rockingham_asphalt','track_drag':'rockingham_asphalt','track_pit':'rockingham_asphalt','roads_asphalt':'rockingham_asphalt_old','roads_dirt':'rockingham_dirt_road','verges':'rockingham_cap'}
def group_of(R):
    n=R['name']
    if n.startswith('infield_course'):return 'track_infield'
    if n.startswith('south_short_tracks') or n=='short_track_link':return 'track_short'
    if R['region']=='dragway':return 'track_drag'
    if n.startswith('pit_'):return 'track_pit'
    return 'roads_dirt' if R['surface']=='dirt' else 'roads_asphalt'
def strip(M,mat,A,B,hint,tile=3.0):
    """quad strip between 3D polylines A and B (n,3); triangles oriented so the normal agrees with hint (3,)"""
    A=np.asarray(A,float);B=np.asarray(B,float);n=len(A)
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(A,axis=0),axis=1))];wd=np.linalg.norm(B-A,axis=1)
    UV=np.vstack([np.c_[np.zeros(n),s/tile],np.c_[wd/tile,s/tile]]);Vv=np.vstack([A,B]);T=[]
    for i in range(n-1):
        a,b,c,d=i,i+1,n+i+1,n+i;T+=[(a,d,c),(a,c,b)]
    T=np.array(T);fn=np.cross(Vv[T[:,1]]-Vv[T[:,0]],Vv[T[:,2]]-Vv[T[:,0]]).sum(0)
    if np.dot(fn,hint)<0:T=T[:,[0,2,1]]
    M.add(mat,Vv,UV,T)
def lstrip(M,mat,A,B):
    """line quad strip: UV is a plain 0..1 so a flat colour material is enough; normal up"""
    strip(M,mat,A,B,(0,0,1),tile=1.0)
# ------------------------------------------------------------ road surfaces: one welded mesh per surface group
import shapely
from shapely.geometry import Polygon,MultiPolygon,Point
from shapely.ops import unary_union
RIB,TUN=IP.plan(Zo,V)
tang=lambda xy:(lambda t:t/(np.linalg.norm(t,axis=1,keepdims=True)+1e-9))(np.gradient(xy,axis=0))
allpts=np.vstack([R['xy'] for R in RIB]);allhw=np.concatenate([R['w']/2 for R in RIB]);allown=np.concatenate([[i]*len(R['xy']) for i,R in enumerate(RIB)])
allt=np.vstack([tang(R['xy']) for R in RIB]);akd=cKDTree(allpts)
def clear_of_others(i,pts,margin=0.5):
    """True where the point is not inside another ribbon's corridor"""
    ok=np.ones(len(pts),bool)
    for k,p in enumerate(pts):
        for j in akd.query_ball_point(p,12.0):
            if allown[j]!=i and np.hypot(*(allpts[j]-p))<allhw[j]+margin:ok[k]=False;break
    return ok
def runs(ok,minlen=4):
    out=[];i=0
    while i<len(ok):
        if ok[i]:
            j=i
            while j<len(ok) and ok[j]:j+=1
            if j-i>=minlen:out.append(slice(i,j))
            i=j
        else:i+=1
    return out
def ribbon_quads(R):
    xy=R['xy'];t=tang(xy);nl=np.c_[-t[:,1],t[:,0]];hw=R['w'][:,None]/2;L=xy+nl*hw;Rr=xy-nl*hw
    q=np.stack([Rr[:-1],Rr[1:],L[1:],L[:-1]],1);return [shapely.make_valid(Polygon(c)) for c in q]
def ribbon_samples(R,step=0.75):
    xy=R['xy'];seg=IP._arc(xy);k=np.arange(0,seg[-1]+0.01,step);C=np.c_[np.interp(k,seg,xy[:,0]),np.interp(k,seg,xy[:,1])]
    t=np.gradient(C,axis=0);t/=np.linalg.norm(t,axis=1,keepdims=True)+1e-9
    return C,np.interp(k,seg,R['z']),np.interp(k,seg,R['cam']),np.c_[-t[:,1],t[:,0]],np.interp(k,seg,R['w'])/2
class HF:
    """height field of a set of ribbons: weighted blend of the nearest ribbon samples (z + camber*lateral)"""
    def __init__(s,ribs):
        S=[ribbon_samples(R) for R in ribs];s.C=np.vstack([a[0] for a in S]);s.Z=np.concatenate([a[1] for a in S]);s.CAM=np.concatenate([a[2] for a in S]);s.NL=np.vstack([a[3] for a in S]);s.HW=np.concatenate([a[4] for a in S]);s.kd=cKDTree(s.C)
    def __call__(s,P):
        P=np.atleast_2d(P);d,i=s.kd.query(P,k=8);lat=((P[:,None,:]-s.C[i])*s.NL[i]).sum(-1);hw=s.HW[i]
        zi=s.Z[i]+s.CAM[i]*np.clip(lat,-hw,hw);w=np.exp(-(d/(hw*0.8+0.5))**2*2)+1e-9
        w=w*np.where(np.abs(lat)>hw*1.15+1.5,1e-3,1.0);return (w*zi).sum(1)/w.sum(1)
def disc_poly(c,r,n=18):
    a=np.linspace(0,2*np.pi,n,endpoint=False);return Polygon(np.c_[c[0]+r*np.cos(a),c[1]+r*np.sin(a)])
# ---- junction patches: a disc where two or more ribbon ends meet (fills the wedge the angled end caps leave)
_ep=[(i,e,R['xy'][e]) for i,R in enumerate(RIB) for e in (0,-1)]
_ek=cKDTree(np.array([p for _,_,p in _ep]));_np=0;_done=set();DISCS={g:[] for g in GROUPS}
for k,(i,e,p) in enumerate(_ep):
    if k in _done or RIB[i]['surface']=='dirt':continue
    nb_=[j for j in _ek.query_ball_point(p,1.5) if _ep[j][0]!=i and RIB[_ep[j][0]]['surface']!='dirt']
    if not nb_:continue
    grp_=[k]+nb_;_done.update(grp_)
    r_=max(float(RIB[_ep[j][0]]['w'][_ep[j][1]]) for j in grp_)/2*0.98;DISCS[group_of(RIB[i])].append(disc_poly(p,r_));_np+=1
print('junction patches',_np)
# the two ovals of the south short track meet here; the traced centre lines stop 14 m short of each other -> bridge them
DISCS['track_short'].append(Polygon([(20,-452.5),(44,-452.5),(44,-437),(20,-437)]))
# ---- group polygons
PRIO=['track_pit','track_infield','track_short','track_drag','roads_asphalt','roads_dirt']
POLY={};HFS={}
for g in PRIO[:-1]:
    rs=[R for R in RIB if group_of(R)==g]
    if not rs:continue
    qs=[q for R in rs for q in ribbon_quads(R)]+DISCS[g]
    P=unary_union(qs).buffer(0.02).buffer(-0.02)
    if g=='track_short':P=P.buffer(7.5).buffer(-7.5)      # close the slivers between the paired banked-curve ribbons
    POLY[g]=P;HFS[g]=HF(rs)
band_poly=shapely.make_valid(Polygon(np.vstack([V[:,0,:2],V[::-1,-1,:2]]))).buffer(0)
ASP_ALL=unary_union([POLY[g] for g in PRIO if g!='roads_dirt' and g in POLY])
HF_ASP=HF([R for R in RIB if R['surface']!='dirt'])
# ---- dirt / gravel roads: drop the stretches whose edge would lie on or alongside asphalt (a duplicate traced road), then cut what is left at the asphalt edge
_bd=np.array(shapely.segmentize(ASP_ALL.boundary,1.0).geoms[0].coords) if False else np.vstack([np.array(g.coords) for g in shapely.get_parts(shapely.segmentize(ASP_ALL.boundary,1.0))])
_bkd=cKDTree(_bd)
def sdist(P):
    P=np.atleast_2d(P);ins=shapely.contains_xy(ASP_ALL,P[:,0],P[:,1]);d=_bkd.query(P)[0];return np.where(ins,-d,d)
def trim_dirt2(R):
    xy,z,w,cam=R['xy'],R['z'],R['w'],R['cam'];seg=IP._arc(xy);k=np.unique(np.r_[np.arange(0,seg[-1],1.0),seg[-1]])
    P=np.c_[np.interp(k,seg,xy[:,0]),np.interp(k,seg,xy[:,1])];Z=np.interp(k,seg,z);Wd=np.interp(k,seg,w);C=np.interp(k,seg,cam)
    ok=sdist(P)>Wd/2+0.3;out=[];i=0
    while i<len(k):
        if not ok[i]:i+=1;continue
        j=i
        while j<len(k) and ok[j]:j+=1
        if j-i>=4:
            Pp=P[i:j].copy();Zp=Z[i:j].copy();Wp=Wd[i:j].copy();Cp=C[i:j].copy()
            if i>0:
                t=Pp[0]-Pp[3];t/=np.linalg.norm(t)+1e-9;e=Pp[0]+t*(Wp[0]/2+0.6);Pp=np.vstack([e,Pp]);Zp=np.r_[Zp[0],Zp];Wp=np.r_[Wp[0],Wp];Cp=np.r_[Cp[0],Cp]
            if j<len(k):
                t=Pp[-1]-Pp[-4];t/=np.linalg.norm(t)+1e-9;e=Pp[-1]+t*(Wp[-1]/2+0.6);Pp=np.vstack([Pp,e]);Zp=np.r_[Zp,Zp[-1]];Wp=np.r_[Wp,Wp[-1]];Cp=np.r_[Cp,Cp[-1]]
            out.append(dict(R,xy=Pp,z=Zp,w=Wp,cam=Cp))
        i=j
    return out
DIRT=[q for R in RIB if R['surface']=='dirt' for q in trim_dirt2(R)]
print('dirt roads: %d ribbons -> %d pieces'%(sum(R['surface']=='dirt' for R in RIB),len(DIRT)))
json.dump([dict(xy=np.round(R['xy'],2).tolist(),w=np.round(R['w'],2).tolist()) for R in DIRT],open('../build/dirt_pieces.json','w'))
if DIRT:POLY['roads_dirt']=unary_union([q for R in DIRT for q in ribbon_quads(R)]).buffer(0.02).buffer(-0.02);HFS['roads_dirt']=HF(DIRT)
hi=None
for g in PRIO:                                    # higher priority surfaces cut out of lower ones: no overlap, no z-fighting
    if g not in POLY:continue
    if g=='roads_dirt':POLY[g]=POLY[g].difference(ASP_ALL.buffer(-0.2)).difference(band_poly)
    elif hi is not None:POLY[g]=POLY[g].difference(hi)
    hi=POLY[g] if hi is None else hi.union(POLY[g])
# ---- terrain never above a road surface: wherever a road mesh lies, pull the terrain 7 cm below it (junction carves overlap and can leave ground poking through)
HF_ALL=HF(RIB);nfix=0
for _g in list(POLY)+['*']:                       # each surface group lowers the terrain under ITS OWN height field (the blended one can sit above a group's mesh)
    _hf=HF_ALL if _g=='*' else HFS.get(_g,HF_ALL);_pl=unary_union(list(POLY.values())) if _g=='*' else POLY[_g];_all=_pl.buffer(1.5)
    for gm in (_all.geoms if hasattr(_all,'geoms') else [_all]):
        x0,y0,x1,y1=gm.bounds;i0=int(max(np.floor(x0-IP.X0-1),0));i1=int(min(np.ceil(x1-IP.X0+1),IP.N-1));j0=int(max(np.floor(y0-IP.Y0-1),0));j1=int(min(np.ceil(y1-IP.Y0+1),IP.N-1))
        gx,gy=np.meshgrid(IP.X0+np.arange(i0,i1+1)+.5,IP.Y0+np.arange(j0,j1+1)+.5);m=shapely.contains_xy(gm,gx.ravel(),gy.ravel())
        if not m.any():continue
        P=np.c_[gx.ravel()[m],gy.ravel()[m]];zr=_hf(P)-0.07;jj,ii=np.nonzero(m.reshape(gx.shape))
        cur=Zf[j0+jj,i0+ii];hit=cur>zr;Zf[j0+jj[hit],i0+ii[hit]]=zr[hit];nfix+=int(hit.sum())
np.save('../build/terrain4096_z.npy',Zf.astype('f4'));print('terrain nodes lowered under road meshes:',nfix)
def tri_mesh(M,mat,poly,zfun,tile=3.0,dz=0.0,skirt=0.35,skirt_mat=None,sub=True):
    """constrained-Delaunay triangulate a (multi)polygon, z from zfun at every vertex, planar UV, plus a skirt down the outline"""
    geoms=[g for g in (poly.geoms if hasattr(poly,'geoms') else [poly]) if g.geom_type=='Polygon' and g.area>0.5]
    nt=0;ns=0
    for g in geoms:
        g=shapely.segmentize(shapely.geometry.polygon.orient(g.simplify(0.03),1.0),1.2)
        tr=shapely.constrained_delaunay_triangles(g)
        co=np.array([t.exterior.coords[:3] for t in tr.geoms]) if len(tr.geoms) else np.zeros((0,3,2))
        if not len(co):continue
        flat=co.reshape(-1,2);key=np.round(flat/0.002).astype(np.int64);_,ui,inv=np.unique(key,axis=0,return_index=True,return_inverse=True)
        Pv=flat[ui];T=inv.reshape(-1,3)
        if sub:                                               # a long triangle edge passing THROUGH other mesh vertices (collinear boundary points) is a T-junction crack: fan-split such triangles at those vertices
            kdv=cKDTree(Pv)
            for _r in range(6):
                nt_=[];chg=False
                for tr in T:
                    done=False
                    for e in range(3):
                        i0_,i1_,ic_=tr[e],tr[(e+1)%3],tr[(e+2)%3];A_=Pv[i0_];B_=Pv[i1_];L_=np.linalg.norm(B_-A_)
                        if L_<3.0:continue
                        cand=[j for j in kdv.query_ball_point((A_+B_)/2,L_/2+0.05) if j not in (i0_,i1_)]
                        if not cand:continue
                        cp=Pv[cand];u_=(B_-A_)/L_;tt=(cp-A_)@u_;dd=np.abs((cp-A_)@np.array([-u_[1],u_[0]]));ok_=(dd<0.03)&(tt>0.02)&(tt<L_-0.02)
                        if not ok_.any():continue
                        ch=[cand[q] for q in np.nonzero(ok_)[0][np.argsort(tt[ok_])]];seq=[i0_]+ch+[i1_]
                        for q in range(len(seq)-1):nt_.append((seq[q],seq[q+1],ic_))
                        done=True;chg=True;break
                    if not done:nt_.append(tuple(tr))
                T=np.array(nt_)
                if not chg:break
        Zv=zfun(Pv)+dz
        a,b,c=Pv[T[:,0]],Pv[T[:,1]],Pv[T[:,2]];cr=(b[:,0]-a[:,0])*(c[:,1]-a[:,1])-(b[:,1]-a[:,1])*(c[:,0]-a[:,0]);T=np.where((cr<0)[:,None],T[:,[0,2,1]],T)
        M.add(mat,np.c_[Pv,Zv],Pv/tile,T);nt+=len(T)
        if skirt>0:
            for ring in [g.exterior]+list(g.interiors):
                rc=np.array(ring.coords)[:-1];n=len(rc)
                if n<3:continue
                rz=zfun(rc)+dz;V2=np.vstack([np.c_[rc,rz],np.c_[rc,rz-skirt]]);s_=np.r_[0,np.cumsum(np.hypot(*np.diff(np.vstack([rc,rc[:1]]),axis=0).T))][:n]
                UVs=np.vstack([np.c_[s_/tile,np.zeros(n)],np.c_[s_/tile,np.full(n,skirt/tile)]]);Ts=[]
                for q in range(n):
                    q1=(q+1)%n;Ts+=[(q,n+q,n+q1),(q,n+q1,q1)]      # polygon interior on the left of travel: outward normal on the right
                M.add(skirt_mat or mat,V2,UVs,np.array(Ts));ns+=n
    return nt
for g in PRIO:
    if g not in POLY or POLY[g].is_empty:continue
    dz=-0.03 if g=='roads_dirt' else 0.0
    nt=tri_mesh(GM[g],GMAT[g],POLY[g],HFS[g],dz=dz);print('  surface %-14s %6d tris, area %.0f m2'%(g,nt,POLY[g].area))
# ---- verges: 1.4 m grass between the asphalt edge and the terrain, as one polygon with no road, track, oval band, tunnel or dirt road inside it
tun_polys=[]
for T in TUN:
    u=T['u'];nl_=np.array([-u[1],u[0]]);a=T['xy'][0];b=T['xy'][-1];hwT=IP.TW/2+IP.WT+6.5
    tun_polys.append(Polygon([a+nl_*hwT,b+nl_*hwT,b-nl_*hwT,a-nl_*hwT]))
vg=ASP_ALL.buffer(1.4).difference(unary_union([ASP_ALL,band_poly.buffer(1.5),POLY.get('roads_dirt',Polygon()).buffer(0.1)]+tun_polys))
vg=vg.buffer(-0.05).buffer(0.05)
def zverge(P):
    ze=HF_ASP(P);zo=IP.zsamp(Zf,P[:,0],P[:,1])+0.02;d=_bkd.query(P)[0];t=np.clip(d/1.4,0,1);z=(ze-0.03)*(1-t)+zo*t
    return np.maximum(np.minimum(z,ze-0.03),ze-0.6)       # never above the road surface
nt=tri_mesh(GM['verges'],'rockingham_cap',vg,zverge,skirt=0.0,sub=False);print('  verges',nt,'tris')
RIB_ALL=RIB
NL=0
for i,R in enumerate(RIB):
    xy=R['xy'];t=tang(xy);nl=np.c_[-t[:,1],t[:,0]];hw=R['w'][:,None]/2;z=R['z'];cam=R['cam'];grp=group_of(R)
    hfg=HFS.get(grp)
    # ---- lane lines on asphalt roads
    if R['surface']!='asphalt' or R['w'].mean()<5.0 or R['name'].startswith('pit_stall'):continue
    lines=[(-1,0.35,'rockingham_line_white',0.13),(1,0.35,'rockingham_line_white',0.13)]
    if R['name']=='dragway':lines=[(-1,0.5,'rockingham_line_white',0.15),(1,0.5,'rockingham_line_white',0.15),(0,0.0,'rockingham_line_white',0.15)]
    four=R['region']=='public_road' and R['w'].mean()>=14.0
    if four:                                       # 4-lane highway: 4 x 3.65 m travel lanes, wide shoulders
        lines=[(-1,R['w'].mean()/2-7.3,'rockingham_line_white',0.15),(1,R['w'].mean()/2-7.3,'rockingham_line_white',0.15)]
        lines+=[(0,-0.1,'rockingham_line_yellow',0.12),(0,0.1,'rockingham_line_yellow',0.12)]
        lines+=[('lane',-3.65,'rockingham_line_white',0.12),('lane',3.65,'rockingham_line_white',0.12)]
    elif R['region']=='public_road' and R['w'].mean()>6.5:lines+=[(0,-0.09,'rockingham_line_yellow',0.10),(0,0.09,'rockingham_line_yellow',0.10)]
    arc_=np.r_[0,np.cumsum(np.hypot(*np.diff(xy,axis=0).T))]
    for side,inset,lm,lw in lines:
        dashed=side=='lane'
        lat=(np.full(len(xy),inset) if (side==0 or dashed) else side*(hw[:,0]-inset))
        c=xy+nl*lat[:,None]
        ok=clear_of_others(i,c);ok[:4]=False;ok[-4:]=False
        if dashed:ok&=(arc_%12.0)<3.0                    # 3 m dash, 9 m gap
        for sl in runs(ok,2 if dashed else 4):
            cc=c[sl];nn=nl[sl];lz=hfg(cc)+0.03
            lstrip(ML,lm,np.c_[cc-nn*lw/2,lz],np.c_[cc+nn*lw/2,lz]);NL+=1
# ---- junction markings: a white stop bar across the approaching lane of every minor road that meets a crossing road
NSB=0
for i,R in enumerate(RIB):
    if R['surface']!='asphalt' or R['w'].mean()<5.0 or group_of(R)!='roads_asphalt' or IP._arc(R['xy'])[-1]<25:continue
    xy=R['xy'];arc_=IP._arc(xy);hfg=HFS['roads_asphalt'];T_=tang(xy)
    for e in (0,-1):
        p=xy[e];tin=(xy[0]-xy[min(5,len(xy)-1)]) if e==0 else (xy[-1]-xy[-6]);tin=tin/(np.linalg.norm(tin)+1e-9)
        nb=[j for j in akd.query_ball_point(p,3.0) if allown[j]!=i and RIB[allown[j]]['surface']!='dirt' and group_of(RIB[allown[j]])=='roads_asphalt']
        perp=[j for j in nb if abs(float(np.dot(tin,allt[j])))<0.6]
        if len(perp)<3:continue
        hwo=float(np.max(allhw[perp]));s0=hwo+1.6
        ta=(s0 if e==0 else arc_[-1]-s0);c=np.array([np.interp(ta,arc_,xy[:,0]),np.interp(ta,arc_,xy[:,1])]);hwl=float(np.interp(ta,arc_,R['w']))/2
        rv=np.array([tin[1],-tin[0]]);Lb_=hwl-0.35;pts=np.array([c+rv*q for q in np.linspace(0,Lb_,5)])
        A=pts-tin*0.25;B=pts+tin*0.25
        lstrip(ML,'rockingham_line_white',np.c_[A,hfg(A)+0.03],np.c_[B,hfg(B)+0.03]);NSB+=1
print('stop bars',NSB)
for g in GROUPS[1:]:
    Vr,UVr,Tr=GM[g].arrays();nm_='rockingham_'+g
    write_dae(SRC+nm_+'.dae',nm_,Vr,UVr,Tr);write_dae(SRC+nm_+'_collision.dae','Colmesh-1',Vr,UVr,Tr)
    print('  mesh %-14s materials %s tris %d'%(g,[m for m in Tr if len(Tr[m])],sum(len(t) for t in Tr.values())))
Tr={'x':[]}
print('road ribbons',len(RIB),'line runs',NL)
# ------------------------------------------------------------ oval lines (follow the mesh columns exactly)
S,NC,_=V.shape;d_out,d_in,d_toe=OV['d_out'],OV['d_in'],OV['d_toe'];wdt=d_in-d_out
def colpt(frac):
    """points on the oval mesh at lateral fraction frac (per station array) of the way outer->inner; z lifted 2 cm"""
    f=np.clip(frac,0,1)*(NC-1);i0=np.minimum(f.astype(int),NC-2);a=(f-i0)[:,None]
    r=np.arange(S);P=V[r,i0]*(1-a)+V[r,i0+1]*a;P[:,2]+=0.02;return P
from scipy.ndimage import median_filter as _mf
fr_toe=np.clip((d_toe-d_out)/wdt,0.1,0.9)
fr_toe=_mf(fr_toe,size=101,mode='wrap');fr_toe=gaussian_filter1d(fr_toe,45,mode='wrap')      # the toe line is a smooth painted line: remove station-to-station noise
for fr,lw,mt in ((0.9/(wdt*FTm),0.18,'rockingham_line_white'),(fr_toe,0.2,'rockingham_line_white'),(1-1.0/(wdt*FTm),0.18,'rockingham_line_white')):
    fr=np.broadcast_to(fr,(S,)).copy();C=colpt(fr)
    C=np.c_[gaussian_filter1d(C[:,0],6,mode='wrap'),gaussian_filter1d(C[:,1],6,mode='wrap'),gaussian_filter1d(C[:,2],3,mode='wrap')];C=np.vstack([C,C[:1]])
    t=np.gradient(C[:,:2],axis=0);t/=np.linalg.norm(t,axis=1,keepdims=True)+1e-9;nl=np.c_[-t[:,1],t[:,0]]
    lstrip(ML,mt,np.c_[C[:,:2]-nl*lw/2,C[:,2]],np.c_[C[:,:2]+nl*lw/2,C[:,2]])
# ------------------------------------------------------------ drag strip: timing/stage lines across the strip and overhead gantries
MG=newmesh();MG.t.setdefault('rockingham_steel',[]);MATS['rockingham_steel']=(0.55,0.56,0.58)
for m_ in (MG,ML):
    for k in MATS:m_.t.setdefault(k,[])
def obox(M,mat,c,a,b,h,tv):
    """oriented box: centre c(3), half sizes a (along tv), b (lateral), h (z)"""
    tv=np.asarray(tv,float)/np.linalg.norm(tv);nv=np.array([-tv[1],tv[0]]);Vv=[]
    for sz in (-1,1):
        for sa,sb in ((-1,-1),(1,-1),(1,1),(-1,1)):
            p=np.asarray(c[:2])+tv*a*sa+nv*b*sb;Vv.append([p[0],p[1],c[2]+sz*h])
    Vv=np.array(Vv);T=[(0,2,1),(0,3,2),(4,5,6),(4,6,7)]
    for k in range(4):
        i,j=k,(k+1)%4;T+=[(i,j,4+j),(i,4+j,4+i)]
    T=np.array(T);fn=np.cross(Vv[T[:,1]]-Vv[T[:,0]],Vv[T[:,2]]-Vv[T[:,0]])
    cen=Vv.mean(0);fc=(Vv[T[:,0]]+Vv[T[:,1]]+Vv[T[:,2]])/3
    flip=((fc-cen)*fn).sum(1)<0;T[flip]=T[flip][:,[0,2,1]]
    M.add(mat,Vv,np.zeros((8,2)),T)
DR=[R for R in RIB if R['name']=='dragway']
if DR:
    R=DR[0];xy=R['xy'];sd=np.r_[0,np.cumsum(np.hypot(*np.diff(xy,axis=0).T))];hwd=R['w'][0]/2
    for sg,kind in ((20.0,'stage'),(20.0+201.17,'eighth'),(20.0+304.8,'thousand'),(20.0+402.34,'finish')):
        i=int(np.searchsorted(sd,sg));p=xy[i];tv=xy[min(i+2,len(xy)-1)]-xy[max(i-2,0)];tv/=np.linalg.norm(tv);nv=np.array([-tv[1],tv[0]]);zc=R['z'][i]
        c0=p-nv*(hwd-0.45);c1=p+nv*(hwd-0.45);w2=0.3 if kind!='stage' else 0.2;zz2=[zc+0.02,zc+0.02]
        lstrip(ML,'rockingham_line_white',np.c_[np.array([c0-tv*w2,c1-tv*w2]),zz2],np.c_[np.array([c0+tv*w2,c1+tv*w2]),zz2])
        if kind in ('stage','eighth','finish'):          # overhead gantry: two legs, a truss beam, light/camera pods over each lane
            for sg2 in (-1,1):
                pp=p+nv*sg2*(hwd+2.2);zg=float(IP.zsamp(Zo,[pp[0]],[pp[1]])[0])
                obox(MG,'rockingham_steel',[pp[0],pp[1],zg+3.6],0.28,0.28,3.8,tv)
            top=zc+7.2
            obox(MG,'rockingham_steel',[p[0],p[1],top],0.35,hwd+2.6,0.35,tv)
            obox(MG,'rockingham_steel',[p[0],p[1],top-0.5],0.12,hwd+2.4,0.12,tv)
            for ln_ in (-0.5,0.5):
                pc=p+nv*ln_*hwd;obox(MG,'rockingham_steel',[pc[0],pc[1],top-1.0],0.35,0.45,0.35,tv)
            obox(MG,'rockingham_steel',[p[0],p[1],top+0.9],0.1,hwd*0.6,0.5,tv)      # sign / timing board
Vg,UVg,Tg=MG.arrays();write_dae(SRC+'rockingham_gantries.dae','rockingham_gantries',Vg,UVg,Tg);write_dae(SRC+'rockingham_gantries_collision.dae','Colmesh-1',Vg,UVg,Tg)
Vl,UVl,Tl=ML.arrays();write_dae(SRC+'rockingham_lines.dae','rockingham_lines',Vl,UVl,Tl)
# ------------------------------------------------------------ tunnels
hwI=IP.TW/2;WT=IP.WT;step=2
bandkd=cKDTree(V.reshape(-1,3)[:,:2]);Vz=V.reshape(-1,3)[:,2]
sm=lambda a,s:gaussian_filter1d(a,s,mode='nearest')
def capz(pts,l):
    zo_=IP.zsamp(Zo,*pts.T);zf_=IP.zsamp(Zf,*pts.T);t=np.clip((abs(l)-3.6)/2.2,0,1);t=t*t*(3-2*t)
    z=zo_*(1-t)+zf_*t+0.03*(1-t)+0.02*t
    dv,iv=bandkd.query(pts);near=dv<7.0;z=np.where(near,np.minimum(z,Vz[iv]-0.05),z)       # never above the track surface
    return z
for T in TUN:
    ix=np.r_[np.arange(0,len(T['xy']),step),len(T['xy'])-1];xy=T['xy'][ix];f=T['floor'][ix];roof=T['roof'][ix];cov=T['covered'][ix];inb=T['inband'][ix];u=T['u'];nl=np.array([-u[1],u[0]])
    P=lambda lat,z:np.c_[xy+(np.outer(lat,nl) if np.ndim(lat) else lat*nl),z]
    zl=IP.zsamp(Zo,*(xy+nl*(hwI+WT)).T);zr=IP.zsamp(Zo,*(xy-nl*(hwI+WT)).T)
    strip(M2,'rockingham_asphalt',P(hwI,f+0.02),P(-hwI,f+0.02),(0,0,1))
    # wall tops: roof level where covered; elsewhere a smooth line 0.2 m above natural ground (never below floor+0.7)
    open_l=sm(np.maximum(zl,f+0.7),6)+0.2;open_r=sm(np.maximum(zr,f+0.7),6)+0.2
    for sgn,wo in ((1,open_l),(-1,open_r)):
        dvb,ivb=bandkd.query(xy+nl*sgn*(hwI+WT/2));wo=np.where(dvb<5.0,np.minimum(wo,Vz[ivb]-0.04),wo)
        wtop=np.where(cov,roof+WT,wo)
        lat_in=sgn*hwI;lat_out=sgn*(hwI+WT);zb=f-0.8
        strip(M2,'rockingham_concrete',P(lat_in,zb),P(lat_in,wtop),(-sgn*nl[0],-sgn*nl[1],0))
        strip(M2,'rockingham_concrete',P(lat_out,zb),P(lat_out,wtop),(sgn*nl[0],sgn*nl[1],0))
        strip(M2,'rockingham_concrete',P(lat_in,wtop),P(lat_out,wtop),(0,0,1))
    idx=np.nonzero(cov)[0]
    if len(idx):
        for a in np.split(idx,np.nonzero(np.diff(idx)>1)[0]+1):
            if len(a)<2:continue
            strip(M2,'rockingham_concrete',P(hwI+WT,roof)[a],P(-hwI-WT,roof)[a],(0,0,-1))
            strip(M2,'rockingham_concrete',P(hwI+WT,roof+WT)[a],P(-hwI-WT,roof+WT)[a],(0,0,1))
            ob=np.array([k for k in a if not inb[k] and not T.get('under',np.zeros(len(inb),bool))[k]])
            lats=np.linspace(7.0,-7.0,29)         # grass cap: over the roof it follows the natural ground, then eases down onto the carved terrain so it meets it with no gap
            for ob_ in (np.split(ob,np.nonzero(np.diff(ob)>1)[0]+1) if len(ob) else []):      # contiguous runs only: a strip must never bridge the band
                if len(ob_)<2:continue
                rows=[np.c_[xy[ob_]+nl*l,capz(xy[ob_]+nl*l,l)] for l in lats]
                for r0,r1 in zip(rows[:-1],rows[1:]):strip(M2,'rockingham_cap',r0,r1,(0,0,1),tile=4.0)
    op=np.nonzero(~cov&~inb)[0]
    for op_ in (np.split(op,np.nonzero(np.diff(op)>1)[0]+1) if len(op) else []):
        if len(op_)<2:continue
        for sgn in (1,-1):
            for l0,l1 in ((hwI+WT-0.05,hwI+WT+1.0),(hwI+WT+1.0,7.0)):
                P0=xy[op_]+nl*sgn*l0;P1=xy[op_]+nl*sgn*l1
                strip(M2,'rockingham_cap',np.c_[P0,capz(P0,l0)],np.c_[P1,capz(P1,l1)],(0,0,1),tile=4.0)
Vt,UVt,Tt=M2.arrays()
write_dae(SRC+'rockingham_tunnels.dae','rockingham_tunnels',Vt,UVt,Tt);write_dae(SRC+'rockingham_tunnels_collision.dae','Colmesh-1',Vt,UVt,Tt)
print('tunnel tris',sum(len(t) for t in Tt.values()),'| lines tris',sum(len(t) for t in Tl.values()))
json.dump([dict(name=T['name'],covered_pct=float(T['covered'].mean()*100),floor_min=float(T['floor'].min()),floor_max=float(T['floor'].max())) for T in TUN],open('../build/tunnels_info.json','w'),indent=1)
if __import__('os').environ.get('DBGP'):
    q=np.array([[-735.5,539.0]]);print('DBG HFS drag',HFS['track_drag'](q),'HF_ALL',HF_ALL(q),'inpoly',POLY['track_drag'].contains(__import__('shapely').geometry.Point(*q[0])),'terrain',Zf[int(539-IP.Y0-.5),int(-735.5-IP.X0-.5)])
