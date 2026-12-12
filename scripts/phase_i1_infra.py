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
    if n=='dragway':return 'track_drag'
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
# ------------------------------------------------------------ road ribbons
RIB,TUN=IP.plan(Zo,V)
tang=lambda xy:(lambda t:t/(np.linalg.norm(t,axis=1,keepdims=True)+1e-9))(np.gradient(xy,axis=0))
allpts=np.vstack([R['xy'] for R in RIB]);allhw=np.concatenate([R['w']/2 for R in RIB]);allown=np.concatenate([[i]*len(R['xy']) for i,R in enumerate(RIB)])
akd=cKDTree(allpts)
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
# ---- junction patches: a flat disc where two or more ribbon ends meet, so the differently-angled end caps leave no wedge gaps
def disc(M,mat,c,z,r,n=18):
    ang=np.linspace(0,2*np.pi,n,endpoint=False);ring=np.c_[c[0]+r*np.cos(ang),c[1]+r*np.sin(ang),np.full(n,z)]
    Vv=np.vstack([[c[0],c[1],z],ring]);T=np.array([(0,1+i,1+(i+1)%n) for i in range(n)])
    UV=np.c_[(Vv[:,0]-c[0])/3.0+.5,(Vv[:,1]-c[1])/3.0+.5];M.add(mat,Vv,UV,T[:,[0,2,1]])
_ep=[(i,e,R['xy'][e]) for i,R in enumerate(RIB) for e in (0,-1)]
_ek=cKDTree(np.array([p for _,_,p in _ep]));_np=0;_done=set()
for k,(i,e,p) in enumerate(_ep):
    if k in _done or RIB[i]['surface']=='dirt':continue
    nb_=[j for j in _ek.query_ball_point(p,1.5) if _ep[j][0]!=i and RIB[_ep[j][0]]['surface']!='dirt']
    if not nb_:continue
    grp_=[k]+nb_;_done.update(grp_)
    r_=max(float(RIB[_ep[j][0]]['w'][_ep[j][1]]) for j in grp_)/2*0.98;zc=float(np.mean([RIB[_ep[j][0]]['z'][_ep[j][1]] for j in grp_]))
    disc(GM[group_of(RIB[i])],GMAT[group_of(RIB[i])],p,zc+0.0,r_);_np+=1
print('junction patches',_np)
# ---- dirt / gravel roads stop exactly at the edge of any asphalt surface (road, track or the oval band) instead of running underneath it
asp=[R for R in RIB if R['surface']!='dirt']
ak=[];ah=[]
for R in asp:
    seg=IP._arc(R['xy']);k=np.arange(0,seg[-1]+0.01,0.75);ak.append(np.c_[np.interp(k,seg,R['xy'][:,0]),np.interp(k,seg,R['xy'][:,1])]);ah.append(np.interp(k,seg,R['w'])/2)
ak=np.vstack(ak);ah=np.concatenate(ah);akd2=cKDTree(ak);HWMAX=float(ah.max())
from matplotlib.path import Path as _P
bandP=_P(np.vstack([V[:,0,:2],V[::-1,-1,:2]]))
def sdist(p):
    """signed distance to the nearest asphalt surface: negative inside"""
    p=np.atleast_2d(p);d,i=akd2.query(p,k=8);sd=(d-ah[i]).min(1)
    # oval band: distance to the band outline when outside, negative inside
    inb=bandP.contains_points(p)
    return np.where(inb,-1.0,sd)
def trim_dirt(R):
    xy,z,w,cam=R['xy'],R['z'],R['w'],R['cam'];seg=IP._arc(xy);k=np.unique(np.r_[np.arange(0,seg[-1],1.0),seg[-1]])
    P=np.c_[np.interp(k,seg,xy[:,0]),np.interp(k,seg,xy[:,1])];Z=np.interp(k,seg,z);Wd=np.interp(k,seg,w);C=np.interp(k,seg,cam)
    f=sdist(P);out=f>0.05;pieces=[];i=0
    while i<len(k):
        if not out[i]:i+=1;continue
        j=i
        while j<len(k) and out[j]:j+=1
        a,b=i,j                                                       # outside samples a..b-1; refine ends to the boundary
        Pp=[P[q] for q in range(a,b)];Zp=[Z[q] for q in range(a,b)];Wp=[Wd[q] for q in range(a,b)];Cp=[C[q] for q in range(a,b)]
        if a>0:
            t=(0.05-f[a-1])/(f[a]-f[a-1]);t=np.clip(t,0,1);e=P[a-1]+t*(P[a]-P[a-1]);Pp.insert(0,e-(P[a]-P[a-1])*0.2);Zp.insert(0,Z[a]-0.02);Wp.insert(0,Wd[a]);Cp.insert(0,C[a])
        if b<len(k):
            t=(0.05-f[b])/(f[b-1]-f[b]);t=np.clip(t,0,1);e=P[b]+t*(P[b-1]-P[b]);Pp.append(e+(P[b]-P[b-1])*0.2);Zp.append(Z[b-1]-0.02);Wp.append(Wd[b-1]);Cp.append(C[b-1])
        if len(Pp)>=3 and np.hypot(*(Pp[-1]-Pp[0]))>=2.5:pieces.append(dict(R,xy=np.array(Pp),z=np.array(Zp),w=np.array(Wp),cam=np.array(Cp)))
        i=j
    return pieces
RIB2=[]
for R in RIB:
    if R['surface']=='dirt':RIB2+=trim_dirt(R)
    else:RIB2.append(R)
print('dirt roads trimmed to asphalt edges: %d ribbons -> %d pieces'%(sum(R['surface']=='dirt' for R in RIB),sum(R['surface']=='dirt' for R in RIB2)))
RIB_ALL=RIB;RIB=RIB2
NL=0
for i,R in enumerate(RIB):
    xy=R['xy'];t=tang(xy);nl=np.c_[-t[:,1],t[:,0]];hw=R['w'][:,None]/2;z=R['z'];cam=R['cam'];grp=group_of(R);mat=GMAT[grp];Mm=GM[grp]
    zr=z-cam*hw[:,0];zl=z+cam*hw[:,0]
    Aa=np.c_[xy-nl*hw,zr];Bb=np.c_[xy+nl*hw,zl]
    strip(Mm,mat,Aa,Bb,(0,0,1))
    sk=0.35                                              # skirts hide any gap between the mesh edge and the terrain
    strip(Mm,mat,Aa-[0,0,sk],Aa,(-nl[len(nl)//2][0],-nl[len(nl)//2][1],0))
    strip(Mm,mat,Bb,Bb-[0,0,sk],(nl[len(nl)//2][0],nl[len(nl)//2][1],0))
    # ---- 1.4 m verge on each side: runs from the road edge to the carved terrain so there is no lip between road and ground
    for sg_,E_,zE_ in ((-1,Aa,zr),(1,Bb,zl)):
        out=E_[:,:2]+sg_*nl*1.4;zo_=IP.zsamp(Zf,out[:,0],out[:,1])+0.02
        zo_=np.maximum(np.minimum(zo_,zE_+0.35),zE_-0.6)       # never a wall: cap the climb / drop
        okv=clear_of_others(i,out,0.3)&clear_of_others(i,E_[:,:2]+sg_*nl*0.4,0.3);okv[:3]=False;okv[-3:]=False
        for sl in runs(okv,3):strip(GM['verges'],'rockingham_cap',E_[sl],np.c_[out[sl],zo_[sl]],(0,0,1),tile=3.0)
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
        c=xy+nl*lat[:,None];zc=z+cam*lat+0.02
        ok=clear_of_others(i,c);ok[:4]=False;ok[-4:]=False
        if dashed:ok&=(arc_%12.0)<3.0                    # 3 m dash, 9 m gap
        for sl in runs(ok,2 if dashed else 4):
            cc=c[sl];nn=nl[sl];lz=zc[sl]
            lstrip(ML,lm,np.c_[cc-nn*lw/2,lz],np.c_[cc+nn*lw/2,lz]);NL+=1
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
fr_toe=np.clip((d_toe-d_out)/wdt,0.1,0.9)
for fr,lw,mt in ((0.9/(wdt*FTm),0.18,'rockingham_line_white'),(fr_toe,0.2,'rockingham_line_white'),(1-1.0/(wdt*FTm),0.18,'rockingham_line_white')):
    fr=np.broadcast_to(fr,(S,)).copy();C=colpt(fr);C=np.vstack([C,C[:1]])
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
sm=lambda a,s:gaussian_filter1d(a,s,mode='nearest')
for T in TUN:
    ix=np.r_[np.arange(0,len(T['xy']),step),len(T['xy'])-1];xy=T['xy'][ix];f=T['floor'][ix];roof=T['roof'][ix];cov=T['covered'][ix];inb=T['inband'][ix];u=T['u'];nl=np.array([-u[1],u[0]])
    P=lambda lat,z:np.c_[xy+(np.outer(lat,nl) if np.ndim(lat) else lat*nl),z]
    zl=IP.zsamp(Zo,*(xy+nl*(hwI+WT)).T);zr=IP.zsamp(Zo,*(xy-nl*(hwI+WT)).T)
    strip(M2,'rockingham_asphalt',P(hwI,f+0.02),P(-hwI,f+0.02),(0,0,1))
    # wall tops: roof level where covered; elsewhere a smooth line 0.2 m above natural ground (never below floor+0.7)
    open_l=sm(np.maximum(zl,f+0.7),6)+0.2;open_r=sm(np.maximum(zr,f+0.7),6)+0.2
    for sgn,wo in ((1,open_l),(-1,open_r)):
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
            ob=np.array([k for k in a if not inb[k]])
            if len(ob)>=2:
                lats=np.linspace(5.2,-5.2,13)         # grass cap following the natural ground, wider than the carved trench
                rows=[np.c_[xy[ob]+nl*l,IP.zsamp(Zo,*(xy[ob]+nl*l).T)+(0.03 if abs(l)<4.6 else -0.01)] for l in lats]
                for r0,r1 in zip(rows[:-1],rows[1:]):strip(M2,'rockingham_cap',r0,r1,(0,0,1),tile=4.0)
    op=np.nonzero(~cov&~inb)[0]
    if len(op)>=2:
        for sgn in (1,-1):
            for l0,l1 in ((hwI+WT-0.05,hwI+WT+1.0),(hwI+WT+1.0,6.2)):   # blend zone of the terrain beyond is graded by IP.carve_tunnels (3.2 m)

                z0=IP.zsamp(Zo,*(xy[op]+nl*sgn*l0).T)+(0.03 if l0<5 else 0.0);z1=IP.zsamp(Zo,*(xy[op]+nl*sgn*l1).T)+(0.03 if l1<5 else -0.02)
                strip(M2,'rockingham_cap',np.c_[xy[op]+nl*sgn*l0,z0],np.c_[xy[op]+nl*sgn*l1,z1],(0,0,1),tile=4.0)
Vt,UVt,Tt=M2.arrays()
write_dae(SRC+'rockingham_tunnels.dae','rockingham_tunnels',Vt,UVt,Tt);write_dae(SRC+'rockingham_tunnels_collision.dae','Colmesh-1',Vt,UVt,Tt)
print('tunnel tris',sum(len(t) for t in Tt.values()),'| lines tris',sum(len(t) for t in Tl.values()))
json.dump([dict(name=T['name'],covered_pct=float(T['covered'].mean()*100),floor_min=float(T['floor'].min()),floor_max=float(T['floor'].max())) for T in TUN],open('../build/tunnels_info.json','w'),indent=1)
