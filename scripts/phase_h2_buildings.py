"""Phase H2: every building is its own independent mesh (one DAE + collision each, origin at its footprint centre).
Ordinary buildings = oriented boxes with gable/flat roofs; grandstands = swept tiered seating with fascia, back wall and canopy.
Run from data/ after phase_d3_build.py. Writes ../build/art_src/bld_NN.dae (+_collision) and buildings_manifest.json."""
import numpy as np,json,os,glob
from matplotlib.path import Path
from scipy.ndimage import map_coordinates,median_filter,uniform_filter1d,gaussian_filter1d
src=open('../scripts/phase_d3_build.py').read();exec(src[:src.index('def wall_run')])   # Mesh,write_dae,MATS,zt,FT
SRC='../build/art_src/'
for _k,_c in (('rockingham_facade_office',(.8,.78,.74)),('rockingham_facade_shed',(.6,.62,.6)),('rockingham_facade_block',(.72,.7,.65)),('rockingham_roof_flat',(.5,.5,.5))):MATS[_k]=_c
for f in glob.glob(SRC+'bld_*.dae'):os.remove(f)
B=json.load(open('buildings_v2.json'));dsm=np.load('dsm_3ft_wide.npy');dsm_f=median_filter(dsm,size=5)
dsm_at=lambda xf,yf:map_coordinates(dsm_f,[(np.asarray(yf)+2400)/3-.5,(np.asarray(xf)+2400)/3-.5],order=1,mode='nearest')
pr=np.load('oval_midline_profiles.npz');MX,MY,NX,NY=pr['X'],pr['Y'],pr['nx'],pr['ny'];n=len(MX)
ec=np.load('edge_curves.npz');d_out=ec['d_out']
from scipy.spatial import cKDTree
V=np.load('../build/oval_mesh_data.npz')['V'];trk=cKDTree(np.vstack([V[:,0,:2],V[:,-1,:2]]))
# road corridors (asphalt roads, tracks, pit): a building must never sit on a road
_rd=json.load(open('../build/levels/rockingham/roads.json'));_rm=json.load(open('../build/levels/rockingham/roads_meta.json'))
_rp=[];_rh=[]
for _r,_m in zip(_rd,_rm):
    if _m['surface']=='dirt' or _m['name']=='oval_ai_line' or len(_r)<2:continue
    _P=np.array([n[:2] for n in _r],float);_W=np.array([n[3] for n in _r],float)
    _s=np.r_[0,np.cumsum(np.hypot(*np.diff(_P,axis=0).T))];_k=np.arange(0,_s[-1]+.01,2.0)
    _rp.append(np.c_[np.interp(_k,_s,_P[:,0]),np.interp(_k,_s,_P[:,1])]);_rh.append(np.interp(_k,_s,_W)/2)
_rkd=cKDTree(np.vstack(_rp));_rhw=np.concatenate(_rh)
def on_road(hm,pad=1.5):
    # sample the hull outline and interior
    hm=np.asarray(hm);c=hm.mean(0);pts=[c]
    for a,b in zip(hm,np.roll(hm,-1,axis=0)):pts+= [a+(b-a)*t for t in np.linspace(0,1,12)]
    for t in (0.33,0.66):pts+=[c+(h-c)*t for h in hm]
    pts=np.array(pts);d,i=_rkd.query(pts);return bool((d<_rhw[i]+pad).any())
def min_rect(h):
    best=None
    for a in np.deg2rad(np.arange(0,90,0.5)):
        c,s=np.cos(a),np.sin(a);R=np.array([[c,s],[-s,c]]);q=h@R.T;mn,mx=q.min(0),q.max(0);ar=np.prod(mx-mn)
        if best is None or ar<best[0]:best=(ar,a,mn,mx)
    _,a,mn,mx=best;c,s=np.cos(a),np.sin(a);R=np.array([[c,s],[-s,c]])
    return np.array([[mn[0],mn[1]],[mx[0],mn[1]],[mx[0],mx[1]],[mn[0],mx[1]]])@R,mx-mn
def quad(M,mat,p0,p1,p2,p3,t=4.0,tu=None,tv=None,v0=0.0):
    P=np.array([p0,p1,p2,p3],float);L=np.linalg.norm(P[1]-P[0]);H=np.linalg.norm(P[3]-P[0])
    tu=tu or t;tv=tv or t
    M.add(mat,P,[[0,v0/tv],[L/tu,v0/tv],[L/tu,(v0+H)/tv],[0,(v0+H)/tv]],[(0,1,2),(0,2,3)])
def tri(M,mat,p0,p1,p2):M.add(mat,np.array([p0,p1,p2],float),[[0,0],[1,0],[.5,.6]],[(0,1,2)])
def cuboid(M,mat,c,sx,sy,sz,yaw=0.0):
    cs,sn=np.cos(yaw),np.sin(yaw);Vv=[]
    for z in (0,sz):
        for ox,oy in ((-sx/2,-sy/2),(sx/2,-sy/2),(sx/2,sy/2),(-sx/2,sy/2)):Vv.append([c[0]+ox*cs-oy*sn,c[1]+ox*sn+oy*cs,c[2]+z])
    T=[(0,2,1),(0,3,2),(4,5,6),(4,6,7)]
    for k in range(4):
        i,j=k,(k+1)%4;T+=[(i,j,4+j),(i,4+j,4+i)]
    M.add(mat,np.array(Vv),np.zeros((8,2)),np.array(T))
def box(M,corn,zb,ze,rise,gz=0.0,kind='block'):
    wallmat={'office':'rockingham_facade_office','shed':'rockingham_facade_shed','block':'rockingham_facade_block'}[kind];roofmat='rockingham_roof'
    st=4.0 if kind!='office' else max(3.4,(ze-gz)/max(round((ze-gz)/3.6),1))
    for i in range(4):
        a=corn[i];b=corn[(i+1)%4];quad(M,wallmat,(*a,zb),(*b,zb),(*b,ze),(*a,ze),tu=6.0,tv=st,v0=zb-gz)
    L01=np.linalg.norm(corn[1]-corn[0]);L12=np.linalg.norm(corn[2]-corn[1]);ctr=corn.mean(0)
    if rise<=0.3:
        P=np.array([[*corn[i],ze] for i in range(4)]);M.add('rockingham_roof_flat',P,P[:,:2]/4,[(0,1,2),(0,2,3)])
        # parapet (inner + top face) and rooftop units
        inn=ctr+(corn-ctr)*np.maximum(1-0.35/np.linalg.norm(corn-ctr,axis=1,keepdims=True),0.5)
        for i in range(4):
            a,b=corn[i],corn[(i+1)%4];ai,bi=inn[i],inn[(i+1)%4]
            quad(M,wallmat,(*a,ze),(*b,ze),(*b,ze+0.55),(*a,ze+0.55),tu=6.0,tv=st,v0=ze-gz)
            quad(M,'rockingham_building_wall',(*a,ze+0.55),(*b,ze+0.55),(*bi,ze+0.55),(*ai,ze+0.55),t=2.0)
            quad(M,'rockingham_building_wall',(*bi,ze),(*ai,ze),(*ai,ze+0.55),(*bi,ze+0.55),t=2.0)
        area=L01*L12
        if area>150:
            rng_=np.random.default_rng(int(abs(ctr[0]*7+ctr[1])))
            for _ in range(int(min(area/250,6))+1):
                u_=rng_.uniform(-.3,.3,2);p=ctr+(corn[1]-corn[0])*u_[0]+(corn[3]-corn[0])*u_[1]
                cuboid(M,'rockingham_roof',(p[0],p[1],ze),2.0,1.5,0.9,float(np.arctan2(*(corn[1]-corn[0])[::-1])))
        return
    if L01>=L12:A0,A1,B0,B1=corn[0],corn[1],corn[2],corn[3];R0=(corn[0]+corn[3])/2;R1=(corn[1]+corn[2])/2;G=[(corn[1],corn[2],R1),(corn[3],corn[0],R0)]
    else:A0,A1,B0,B1=corn[1],corn[2],corn[3],corn[0];R0=(corn[1]+corn[0])/2;R1=(corn[2]+corn[3])/2;G=[(corn[2],corn[3],R1),(corn[0],corn[1],R0)]
    zr=ze+rise
    # eaves overhang 0.5 m across the slope
    ov=lambda a,r:(lambda d:d/np.linalg.norm(d)*0.5)(a-r)
    E0,E1,F0,F1=A0+ov(A0,R0),A1+ov(A1,R1),B0+ov(B0,R0),B1+ov(B1,R1)
    dz=0.5*rise/max(np.linalg.norm(A0-R0),1e-3)
    quad(M,roofmat,(*E0,ze-dz),(*E1,ze-dz),(*R1,zr),(*R0,zr),4.0);quad(M,roofmat,(*F0,ze-dz),(*F1,ze-dz),(*R0,zr),(*R1,zr),4.0)
    for a,b,r in G:tri(M,wallmat,(*a,ze),(*b,ze),(*r,zr))
def strip(M,mat,A,Bp,hint,tile=4.0,vscale=None):
    A=np.asarray(A,float);Bp=np.asarray(Bp,float);m=len(A)
    s=np.r_[0,np.cumsum(np.linalg.norm(np.diff(A,axis=0),axis=1))];wd=np.linalg.norm(Bp-A,axis=1)
    UV=np.vstack([np.c_[s/tile,np.zeros(m)],np.c_[s/tile,wd/tile]]);Vv=np.vstack([A,Bp]);T=[]
    for i in range(m-1):T+=[(i,i+1,m+i+1),(i,m+i+1,m+i)]
    T=np.array(T);fn=np.cross(Vv[T[:,1]]-Vv[T[:,0]],Vv[T[:,2]]-Vv[T[:,0]]).sum(0)
    if np.dot(fn,hint)<0:T=T[:,[0,2,1]]
    M.add(mat,Vv,UV,T)
def dist_mid(xf,yf):
    xf=np.asarray(xf).ravel();yf=np.asarray(yf).ravel();out=np.empty(len(xf));MXs,MYs=MX[::4],MY[::4]
    for i in range(0,len(xf),4000):out[i:i+4000]=np.sqrt(((xf[i:i+4000,None]-MXs)**2+(yf[i:i+4000,None]-MYs)**2).min(1))
    return out
def stand(M,b):
    hull=np.array(b['hull']);gz=b['ground_z']*FT;path=Path(hull)
    # cross-section height profile (ft above ground vs ft from track centre-line), simplified
    x0,y0=hull.min(0);x1,y1=hull.max(0);gx,gy=np.meshgrid(np.arange(x0,x1,4.0),np.arange(y0,y1,4.0))
    msk=path.contains_points(np.c_[gx.ravel(),gy.ravel()]).reshape(gx.shape);d=dist_mid(gx,gy).reshape(gx.shape)[msk];hh=(dsm_at(gx,gy)-b['ground_z'])[msk]
    bins=np.arange(d.min(),d.max()+8,8.0);ii=np.digitize(d,bins)
    prof=[(bins[k-1]+4,np.median(hh[ii==k])) for k in np.unique(ii) if (ii==k).sum()>12]
    pd_=np.array([p[0] for p in prof]);ph=np.clip(uniform_filter1d(np.array([p[1] for p in prof]),3,mode='nearest'),4,None)
    keep=[0,len(pd_)-1]
    while True:
        kk=sorted(keep);err=np.abs(np.interp(pd_,pd_[kk],ph[kk])-ph);j=int(err.argmax())
        if err[j]<3.0 or len(keep)>=7:break
        keep.append(j)
    kk=sorted(keep);cd,ch=pd_[kk]*FT,ph[kk]*FT
    H=lambda r:np.interp(r,cd,ch)                        # r = metres from the track centre line
    # sweep stations
    st=np.arange(0,n,4);rs=np.arange(8,140,0.5);rows=[]
    for i in st:
        px=MX[i]-NX[i]*rs/FT;py=MY[i]-NY[i]*rs/FT;ins=path.contains_points(np.c_[px,py])
        if ins.any():rows.append((i,rs[ins][0],rs[ins][-1]))
    rows=np.array(rows)
    if len(rows)<8:return False
    # keep the longest contiguous run
    brk=np.nonzero(np.diff(rows[:,0])>4)[0]+1;parts=np.split(np.arange(len(rows)),brk);part=max(parts,key=len);rows=rows[part]
    ii_=rows[:,0].astype(int);near=gaussian_filter1d(rows[:,1],4,mode='nearest');far=gaussian_filter1d(rows[:,2],4,mode='nearest')
    wall_r=-d_out[ii_]*FT                                  # outer wall distance from the centre line (m)
    near=np.maximum(near,wall_r+7.0);far=np.maximum(far,near+10)
    tread=0.85;riser=0.42;ns=len(ii_);R=[];Zs=[]
    # cross-section polyline template as function of fraction t in [0,1] between near and far
    nk=40
    rg=np.arange(near.min(),far.max()+tread,tread)
    def section(i,nr,fr):
        rr=np.clip(rg,nr,fr);hq=np.floor(H(rr)/riser)*riser;pts=[]
        for j in range(len(rg)-1):
            pts.append((rr[j],hq[j]));pts.append((rr[j+1],hq[j]))
        pts.append((rr[-1],np.floor(H(rr[-1])/riser)*riser))
        return np.array(pts)
    secs=[section(ii_[k],near[k],far[k]) for k in range(ns)];m=len(secs[0])
    def xyz(k,r,hq):
        i=ii_[k];x=(MX[i]-NX[i]*r/FT)*FT;y=(MY[i]-NY[i]*r/FT)*FT;return x,y,gz+hq
    GV=np.zeros((ns,m,3))
    for k in range(ns):
        for j in range(m):GV[k,j]=xyz(k,secs[k][j][0],secs[k][j][1])
    # tiers (seating) mesh
    Vv=GV.reshape(-1,3);T=[]
    for k in range(ns-1):
        for j in range(m-1):
            a,b_,c,d_=k*m+j,k*m+j+1,(k+1)*m+j+1,(k+1)*m+j;T+=[(a,b_,c),(a,c,d_)]
    T=np.array(T);fn=np.cross(Vv[T[:,1]]-Vv[T[:,0]],Vv[T[:,2]]-Vv[T[:,0]]);
    if fn[:,2].sum()<0:T=T[:,[0,2,1]]
    sacc=np.r_[0,np.cumsum(np.linalg.norm(np.diff(GV[:,0,:2],axis=0),axis=1))]
    arc=np.zeros((ns,m))
    for k in range(ns):arc[k]=np.r_[0,np.cumsum(np.linalg.norm(np.diff(GV[k],axis=0),axis=1))]
    UV=np.c_[np.repeat(sacc,m)/4.0,arc.ravel()/4.0]
    M.add('rockingham_concrete',Vv,UV,T)
    zg=lambda p:zt(p[:,0],p[:,1])
    # fascia (near edge) and back wall (far edge): from ground-0.4 up to first/last tier
    for j,hint in ((0,None),(m-1,None)):
        top=GV[:,j,:];bot=top.copy();g=zg(top);bot[:,2]=g-0.5
        out=(GV[:,0,:2].mean(0)-GV[:,-1,:2].mean(0));out/=np.linalg.norm(out)    # direction from far to near edge
        h=np.r_[out*(1 if j==0 else -1),0]
        strip(M,'rockingham_grandstand',bot,top,h,tile=4.0)
    # end walls
    for k,sgn in ((0,-1),(ns-1,1)):
        sec=GV[k];g=zg(sec);bot=sec.copy();bot[:,2]=g-0.5;tang=GV[min(k+1,ns-1),0,:2]-GV[max(k-1,0),0,:2];tang/=np.linalg.norm(tang)
        strip(M,'rockingham_grandstand',bot,sec,np.r_[tang*sgn,0],tile=4.0)
    # canopy over the upper part of the stand
    if b['height_p90_ft']>40:
        j0=int(m*0.45);roofz=GV[:,-1,2]+5.0
        a=GV[:,j0,:].copy();a[:,2]=roofz;c=GV[:,-1,:].copy();c[:,2]=roofz
        extra=(c[:,:2]-a[:,:2]);extra/=np.linalg.norm(extra,axis=1,keepdims=True)+1e-9;c[:,:2]+=extra*2.0
        strip(M,'rockingham_roof',a,c,(0,0,1),tile=4.0);a2=a.copy();c2=c.copy();a2[:,2]-=0.5;c2[:,2]-=0.5
        strip(M,'rockingham_roof',a2,c2,(0,0,-1),tile=4.0);strip(M,'rockingham_roof',a2,a,(-extra.mean(0)[0],-extra.mean(0)[1],0),tile=4.0)
        # columns
        for k in range(0,ns,5):
            p=a[k];base=GV[k,j0,2]
            for dx,dy in ((-.3,-.3),(.3,-.3),(.3,.3),(-.3,.3)):pass
            cx,cy=p[0],p[1];c4=[(cx-.3,cy-.3),(cx+.3,cy-.3),(cx+.3,cy+.3),(cx-.3,cy+.3)]
            for q in range(4):
                u,v=c4[q],c4[(q+1)%4];quad(M,'rockingham_concrete',(*u,base),(*v,base),(*v,p[2]-0.5),(*u,p[2]-0.5),3.0)
    return True
manifest=[];info=[]
for b in B:
    hull=np.array(b['hull']);gz=b['ground_z']*FT;h=b['height_p90_ft']*FT
    if b['id']==11:hull=hull+np.array([20.0,-28.0])/FT      # drag-strip timing building sat on the new staging pad: moved south-east beside the strip, clear of strip, pad, approach link and roads
    isstand=b['height_p90_ft']>25 and b['rect_w_ft']>200
    cx,cy=hull.mean(0)*FT
    M=Mesh()
    if isstand:
        ok=stand(M,b)
        if not ok:continue
    else:
        hm=hull*FT;dmin=trk.query(hm)[0].min()
        if on_road(hm):print('  skip building',b['id'],'(on a road)');continue
        if dmin<7.0:print('  skip building',b['id'],'(%.1f m from track edge)'%dmin);continue
        corn,wd=min_rect(hm);zfl=min(float(zt(*p)[0]) for p in corn)-0.5;ze=gz+max(h,3.0);wd_=np.sort(wd)
        rise=wd_[0]*0.12 if (wd_[0]<=26 and wd_[1]/wd_[0]>=1.6 and h>=3.4) else 0.0
        ar_=wd_[0]*wd_[1];kind='office' if (h>=6.0 and wd_[0]>=10) else ('shed' if (wd_[1]/wd_[0]>=2.2 and h<7.5) else 'block')
        box(M,corn,zfl,ze,rise,gz=gz,kind=kind)
    # centre the mesh on (cx,cy)
    Vb,UVb,Tb=M.arrays();Vb=Vb.copy();Vb[:,0]-=cx;Vb[:,1]-=cy
    nm=f'bld_{b["id"]:02d}'
    write_dae(SRC+nm+'.dae','rockingham_'+nm,Vb,UVb,Tb);write_dae(SRC+nm+'_collision.dae','Colmesh-1',Vb,UVb,Tb)
    manifest.append(dict(id=b['id'],name=nm,pos=[float(cx),float(cy),0.0],stand=bool(isstand)))
    info.append((b['id'],'stand' if isstand else 'box',len(Vb)))
json.dump(manifest,open(SRC+'buildings_manifest.json','w'),indent=1)
print(len(manifest),'buildings');[print(i) for i in info if i[1]=='stand']
