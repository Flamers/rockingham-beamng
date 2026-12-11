"""Phase H1: clean building meshes. Boxes with gable/flat roofs for ordinary buildings; stands as smooth raked prisms
whose cross-section is fitted to the LiDAR (binned median height vs distance from the track). Run from data/."""
import numpy as np,json,re
from matplotlib.path import Path
from scipy.ndimage import map_coordinates,median_filter,uniform_filter1d
src=open('../scripts/phase_d3_build.py').read();exec(src[:src.index('def wall_run')])   # Mesh, write_dae, MATS, zt, FT
SRC='../build/art_src/'
B=json.load(open('buildings_v2.json'));dsm=np.load('dsm_3ft_wide.npy');dsm_f=median_filter(dsm,size=5)
dsm_at=lambda xf,yf:map_coordinates(dsm_f,[(np.asarray(yf)+2400)/3-.5,(np.asarray(xf)+2400)/3-.5],order=1,mode='nearest')
pr=np.load('oval_midline_profiles.npz');MX,MY=pr['X'][::4],pr['Y'][::4]
def dist_track(xf,yf):
    xf=np.asarray(xf).ravel();yf=np.asarray(yf).ravel();out=np.empty(len(xf))
    for i in range(0,len(xf),4000):
        out[i:i+4000]=np.sqrt(((xf[i:i+4000,None]-MX)**2+(yf[i:i+4000,None]-MY)**2).min(1))
    return out
def min_rect(h):
    best=None
    for a in np.deg2rad(np.arange(0,90,0.5)):
        c,s=np.cos(a),np.sin(a);R=np.array([[c,s],[-s,c]]);q=h@R.T;mn,mx=q.min(0),q.max(0);ar=np.prod(mx-mn)
        if best is None or ar<best[0]:best=(ar,a,mn,mx)
    _,a,mn,mx=best;c,s=np.cos(a),np.sin(a);R=np.array([[c,s],[-s,c]])
    corn=np.array([[mn[0],mn[1]],[mx[0],mn[1]],[mx[0],mx[1]],[mn[0],mx[1]]])@R   # CCW
    return corn,mx-mn
bm=Mesh();info=[]
def quad(M,mat,p0,p1,p2,p3,uvs=1/4):
    P=np.array([p0,p1,p2,p3],float)*FT;L=np.linalg.norm(P[1]-P[0]);H=np.linalg.norm(P[3]-P[0])
    M.add(mat,P,[[0,0],[L*uvs,0],[L*uvs,H*uvs],[0,H*uvs]],[(0,1,2),(0,2,3)])
def tri(M,mat,p0,p1,p2):
    P=np.array([p0,p1,p2],float)*FT;M.add(mat,P,[[0,0],[1,0],[.5,.6]],[(0,1,2)])
def box(corn,zb,ze,ridge_rise=0.0,roof='rockingham_roof'):
    W='rockingham_building_wall'
    c=[(*corn[i],0) for i in range(4)]
    L01=np.linalg.norm(corn[1]-corn[0]);L12=np.linalg.norm(corn[2]-corn[1])
    for i in range(4):
        a=corn[i];b=corn[(i+1)%4];quad(bm,W,(*a,zb),(*b,zb),(*b,ze),(*a,ze))
    if ridge_rise<=0.5:
        P=np.array([[*corn[i],ze] for i in range(4)])*FT;uv=np.c_[P[:,0],P[:,1]]/4
        bm.add(roof,P,uv,[(0,1,2),(0,2,3)]);return
    # ridge parallel to the long side
    if L01>=L12:r0=(corn[0]+corn[3])/2;r1=(corn[1]+corn[2])/2;p0,p1,p2,p3=corn
    else:r0=(corn[1]+corn[0])/2;r1=(corn[2]+corn[3])/2;p0,p1,p2,p3=corn[1],corn[2],corn[3],corn[0]
    zr=ze+ridge_rise
    # roof slopes: side p0-p1 -> ridge r0-r1 ; side p2-p3 -> ridge r1-r0 (corners rotate so that p0p1 is the long side)
    if L01>=L12:A0,A1,B0,B1=corn[0],corn[1],corn[2],corn[3];R0,R1=r0,r1;G=[(corn[1],corn[2],r1),(corn[3],corn[0],r0)]
    else:A0,A1,B0,B1=corn[1],corn[2],corn[3],corn[0];R0,R1=r0,r1;G=[(corn[2],corn[3],r1),(corn[0],corn[1],r0)]
    quad(bm,roof,(*A0,ze),(*A1,ze),(*R1,zr),(*R0,zr),1/4);quad(bm,roof,(*B0,ze),(*B1,ze),(*R0,zr),(*R1,zr),1/4)
    for a,b,r in G:tri(bm,W,(*a,ze),(*b,ze),(*r,zr))
CELL=4.0;tot=0
for b in B:
    hull=np.array(b['hull']);gz=b['ground_z'];h=b['height_p90_ft']
    stand=h>25 and b['rect_w_ft']>200
    zfloor=min(float(zt(*(hull[i]*FT))[0]) for i in range(len(hull)))/FT-1.0
    if not stand:
        corn,wd=min_rect(hull);zb=zfloor;ze=gz+max(h,9.0)
        rise=0.0
        if min(wd)<=85 and max(wd)/min(wd)>=1.6 and h>=11:rise=min(wd)*0.12
        box(corn,zb,ze,rise);info.append((b['id'],'box',[round(float(v)) for v in wd],round(h,1)));continue
    # ---- stand
    x0,y0=hull.min(0)-CELL;x1,y1=hull.max(0)+CELL;nx=int(np.ceil((x1-x0)/CELL));ny=int(np.ceil((y1-y0)/CELL))
    cx=x0+(np.arange(nx)+.5)*CELL;cy=y0+(np.arange(ny)+.5)*CELL;GX,GY=np.meshgrid(cx,cy)
    mask=Path(hull).contains_points(np.c_[GX.ravel(),GY.ravel()]).reshape(ny,nx)
    d=dist_track(GX,GY).reshape(ny,nx);hh=(dsm_at(GX,GY)-gz)
    dm=d[mask];bins=np.arange(dm.min(),dm.max()+8,8.0);idx=np.digitize(dm,bins)
    prof=[(bins[k-1]+4,np.median(hh[mask][idx==k])) for k in np.unique(idx) if (idx==k).sum()>12]
    pd_=np.array([p[0] for p in prof]);ph=np.array([p[1] for p in prof]);ph=np.clip(uniform_filter1d(ph,3,mode='nearest'),4,None)
    # simplify the profile: keep points where linear interpolation error > 3 ft
    keep=[0,len(pd_)-1]
    while True:
        kk=sorted(keep);err=np.abs(np.interp(pd_,pd_[kk],ph[kk])-ph);j=int(err.argmax())
        if err[j]<3.0 or len(keep)>=8:break
        keep.append(j)
    kk=sorted(keep);cd,ch=pd_[kk],ph[kk]
    stand_h=lambda dd:np.interp(dd,cd,ch)
    cz=gz+stand_h(d)
    gxv=x0+np.arange(nx+1)*CELL;gyv=y0+np.arange(ny+1)*CELL
    VX,VY=np.meshgrid(gxv,gyv);dv=dist_track(VX,VY).reshape(VX.shape);zv=gz+stand_h(dv)
    used=np.zeros((ny+1,nx+1),bool)
    for dy in (0,1):
        for dx in (0,1):used[dy:dy+ny,dx:dx+nx]|=mask
    vid=-np.ones((ny+1,nx+1),int);vid[used]=np.arange(used.sum())
    V=np.c_[VX[used]*FT,VY[used]*FT,zv[used]*FT];T=[]
    for j,i in zip(*np.nonzero(mask)):T+=[(vid[j,i],vid[j,i+1],vid[j+1,i+1]),(vid[j,i],vid[j+1,i+1],vid[j+1,i])]
    bm.add('rockingham_grandstand',V,np.c_[V[:,0]/4,V[:,1]/4],np.array(T))
    SV=[];SUV=[];ST=[];P=np.pad(mask,1);k0=[0]
    def edge(ax,ay,bx,by):
        ta=(gxv[ax],gyv[ay]);tb=(gxv[bx],gyv[by]);za=zv[ay,ax]*FT;zb_=zv[by,bx]*FT
        ba=float(zt(ta[0]*FT,ta[1]*FT)[0])-0.3;bb=float(zt(tb[0]*FT,tb[1]*FT)[0])-0.3;m=len(SV);k=k0[0];ln=CELL*FT
        SV.extend([[ta[0]*FT,ta[1]*FT,ba],[tb[0]*FT,tb[1]*FT,bb],[tb[0]*FT,tb[1]*FT,zb_],[ta[0]*FT,ta[1]*FT,za]])
        SUV.extend([[k*ln/4,0],[(k+1)*ln/4,0],[(k+1)*ln/4,(zb_-bb)/4],[k*ln/4,(za-ba)/4]]);ST.extend([(m,m+1,m+2),(m,m+2,m+3)]);k0[0]+=1
    for j,i in zip(*np.nonzero(mask)):
        jj,ii=j+1,i+1
        if not P[jj-1,ii]:edge(i,j,i+1,j)
        if not P[jj,ii+1]:edge(i+1,j,i+1,j+1)
        if not P[jj+1,ii]:edge(i+1,j+1,i,j+1)
        if not P[jj,ii-1]:edge(i,j+1,i,j)
    bm.add('rockingham_building_wall',np.array(SV),np.array(SUV),np.array(ST))
    info.append((b['id'],'stand',[(round(float(a)),round(float(c),1)) for a,c in zip(cd,ch)]))
Vb,UVb,Tb=bm.arrays()
write_dae(SRC+'rockingham_buildings.dae','rockingham_buildings',Vb,UVb,Tb);write_dae(SRC+'rockingham_buildings_collision.dae','Colmesh-1',Vb,UVb,Tb)
print('verts',len(Vb),'tris',sum(len(t) for t in Tb.values()))
for i in info:print(i)
