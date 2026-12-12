"""Shared planning for road ribbons, the two turn-4 tunnels and the links joining them. Used by phase_b3 (terrain carve) and phase_i1 (meshes).
All coordinates world metres. Terrain z arrays are 4096x4096, row 0 = south, origin (X0,Y0).
plan(Zorig,V) -> (RIB,TUN)"""
import numpy as np,json
from scipy.ndimage import gaussian_filter,gaussian_filter1d,map_coordinates
from scipy.spatial import cKDTree
from matplotlib.path import Path
FT=0.3048006096;N=4096;X0=-2348.0;Y0=-2048.0
L='../build/levels/rockingham/'
def zsamp(Z,x,y):return map_coordinates(Z,[np.asarray(y)-Y0-.5,np.asarray(x)-X0-.5],order=1,mode='nearest')
sstep=lambda t:(lambda c:c*c*(3-2*c))(np.clip(t,0,1))
# tunnel centre lines traced from the aerial photo (ft, local frame): infield mouth -> outside portal
TUNNELS=[('tunnel_1',(747,143),(953,353)),('tunnel_2',(797,83),(1017,283))]
TW=6.4;TH=4.6;WT=0.4      # internal width / height / wall thickness (m)
CAM_SHORT=0.20            # banked turns of the south short tracks (LiDAR shows 9-12 deg in the turns)
CAM_MAX=0.025             # |cross fall| cap on road surfaces (tan, ~1.4 deg)
CARVE_DROP=0.10;CARVE_CORE=0.6;CARVE_BLEND=5.5     # wide, gentle grading between road edge and natural ground
SURF_OV=json.load(open('../build/road_surface_overrides.json'))   # imagery-checked surface corrections
def _arc(xy):return np.r_[0,np.cumsum(np.hypot(*np.diff(xy,axis=0).T))]
def _raw_ribbons(Z,V):
    roads=json.load(open(L+'roads.json'));meta=json.load(open(L+'roads_meta.json'))
    Zs=gaussian_filter(Z,4.0)
    band=Path(np.vstack([V[:,0,:2],V[::-1,-1,:2]]))
    out=[]
    for r,m in zip(roads,meta):
        if len(r)<2 or m['name']=='oval_ai_line':continue
        P=np.array([n[:2] for n in r],float);W=np.array([n[3] for n in r],float)
        seg=_arc(P)
        if seg[-1]<6:continue
        k=np.linspace(0,seg[-1],max(int(seg[-1]/1.5),4))
        xy=np.c_[np.interp(k,seg,P[:,0]),np.interp(k,seg,P[:,1])];w=np.interp(k,seg,W)
        xy0=xy.copy();xy=np.c_[gaussian_filter1d(xy[:,0],3,mode='nearest'),gaussian_filter1d(xy[:,1],3,mode='nearest')]
        xy[0]=xy0[0];xy[-1]=xy0[-1]          # the smoothing must not pull the ends back: connected roads share an exact end point
        z=gaussian_filter1d(zsamp(Zs,xy[:,0],xy[:,1]),4,mode='nearest')
        keep=~band.contains_points(xy)
        best=(0,0);i=0
        while i<len(keep):
            if keep[i]:
                j=i
                while j<len(keep) and keep[j]:j+=1
                if j-i>best[1]-best[0]:best=(i,j)
                i=j
            else:i+=1
        a,b=best
        if b-a<5:continue
        xy,z,w=xy[a:b],z[a:b],np.maximum(w[a:b],3.0)
        cam=np.zeros(len(xy))
        if m['name'].startswith('south_short_tracks'):
            # straighten the traced straights (least-squares line through every run of near-zero curvature) and taper back onto the traced bends over 28 m, so the
            # straights ease into and out of the turns instead of wobbling / kinking
            sg=_arc(xy);ds=1.5;kk=np.arange(0,sg[-1],ds);Px=np.interp(kk,sg,xy[:,0]);Py=np.interp(kk,sg,xy[:,1]);Wk=np.interp(kk,sg,w)
            th=np.unwrap(np.arctan2(np.gradient(gaussian_filter1d(Py,3)),np.gradient(gaussian_filter1d(Px,3))));cv=np.abs(np.gradient(gaussian_filter1d(th,5))/ds)
            st=cv<0.0045;Q=np.c_[Px,Py].copy();i=0
            while i<len(st):
                if not st[i]:i+=1;continue
                j=i
                while j<len(st) and st[j]:j+=1
                if (j-i)*ds>=70:
                    seg_=np.c_[Px[i:j],Py[i:j]];c0=seg_.mean(0);u_,s_,vt=np.linalg.svd(seg_-c0,full_matrices=False);d_=vt[0];prj=c0+np.outer((seg_-c0)@d_,d_)
                    n_=j-i;tt=np.arange(n_)*ds;L_=tt[-1]+1e-6;wgt=sstep(tt/28.0)*sstep((L_-tt)/28.0)
                    Q[i:j]=seg_*(1-wgt[:,None])+prj*wgt[:,None]
                i=j
            nx_=gaussian_filter1d(Q[:,0],2,mode='nearest');ny_=gaussian_filter1d(Q[:,1],2,mode='nearest');ths=th
            xy=np.c_[nx_,ny_];w=Wk;z=gaussian_filter1d(zsamp(Zs,xy[:,0],xy[:,1]),4,mode='nearest')
            t=np.gradient(xy,axis=0);t/=np.linalg.norm(t,axis=1,keepdims=True)+1e-9;nl=np.c_[-t[:,1],t[:,0]]
            zl=zsamp(Zs,*(xy+nl*w[:,None]/2).T);zr=zsamp(Zs,*(xy-nl*w[:,None]/2).T)
            cam=np.clip(gaussian_filter1d((zl-zr)/w,4,mode='nearest'),-CAM_SHORT,CAM_SHORT)
            # aprons: where two stretches run side by side round a turn, the one on the inside of the bend is the apron -> almost no camber
            kd_=cKDTree(xy);ths_=np.unwrap(np.arctan2(np.gradient(gaussian_filter1d(xy[:,1],3)),np.gradient(gaussian_filter1d(xy[:,0],3))));curv=np.gradient(gaussian_filter1d(ths_,5))/ds
            for q in range(len(xy)):
                for j in kd_.query_ball_point(xy[q],15.0):
                    if abs(j-q)*ds<80:continue
                    off=xy[j]-xy[q]
                    if np.dot(off,nl[q])*np.sign(curv[q]+1e-12)<0 and abs(curv[q])>0.004:cam[q]=np.clip(cam[q],-0.03,0.03);break
            cam=gaussian_filter1d(cam,5,mode='nearest')
        out.append(dict(name=m['name'],surface=SURF_OV.get(m['name'],m.get('surface','asphalt')),region=m['region'],xy=xy,z=z,w=w,cam=cam,fixed=[False,False]))
    return out
def _bezier(P0,P1,P2,P3,step=1.5):
    t=np.linspace(0,1,200)[:,None];B=(1-t)**3*P0+3*(1-t)**2*t*P1+3*(1-t)*t**2*P2+t**3*P3
    s=_arc(B);k=np.arange(0,s[-1],step);k=np.r_[k,s[-1]]
    return np.c_[np.interp(k,s,B[:,0]),np.interp(k,s,B[:,1])]
def _links(rib,tun):
    """roads joining each tunnel mouth to the nearest road"""
    pts=[];own=[]
    for i,R in enumerate(rib):
        pts.append(R['xy']);own+= [i]*len(R['xy'])
    pts=np.vstack(pts);own=np.array(own);kd=cKDTree(pts);out=[]
    for T in tun:
        for end,tag in ((0,'in'),(-1,'out')):
            dirout=-T['u'] if end==0 else T['u'];P0=T['xy'][end]-dirout*1.0
            d,ix=kd.query(P0);P3=pts[ix];tgt=rib[own[ix]]
            dist=np.linalg.norm(P3-P0)
            if dist>120:continue
            P1=P0+dirout*0.4*dist;P2=P3+(P0-P3)*0.3
            xy=_bezier(P0,P1,P2,P3)
            if end==0:pass
            zt=tgt['z'][np.argmin(np.hypot(*(tgt['xy']-P3).T))]
            s=_arc(xy);zf=T['floor'][end]+0.02
            z=zf*(1-sstep(s/s[-1]))+zt*sstep(s/s[-1])
            out.append(dict(name=f"{T['name']}_link_{tag}",surface='asphalt',region='tunnel_link',xy=xy,z=z,w=np.full(len(xy),5.8),cam=np.zeros(len(xy)),fixed=[True,False]))
    return out
def _junctions(rib,V,Lb=18.0):
    """extend every free road end to the road / oval edge it points at and blend its height, flaring the mouth"""
    pts=[];own=[];zz=[]
    for i,R in enumerate(rib):pts.append(R['xy']);zz.append(R['z']);own+= [i]*len(R['xy'])
    pts=np.vstack(pts);zz=np.concatenate(zz);own=np.array(own);kd=cKDTree(pts)
    loc=np.concatenate([np.arange(len(R['xy'])) for R in rib])
    E0=np.c_[V[::3,0,:],np.zeros(len(V[::3]))];E1=np.c_[V[::3,-1,:],np.ones(len(V[::3]))]
    Eall=np.vstack([E0,E1]);ekd=cKDTree(Eall[:,:2]);nj=0
    for i,R in enumerate(rib):
        for end in (0,-1):
            if R['fixed'][0 if end==0 else 1]:continue
            xy,z,w,cam=R['xy'],R['z'],R['w'],R['cam']
            if end==0:xy,z,w,cam=xy[::-1],z[::-1],w[::-1],cam[::-1]
            p=xy[-1];t=xy[-1]-xy[-4];t/=np.linalg.norm(t)+1e-9
            best=None;Ls=50.0 if R['name'].startswith(('south_short','short_track')) else Lb     # short-track loops: close gaps up to 50 m
            eidx=0 if end==0 else len(R['xy'])-1
            for j in kd.query_ball_point(p,Ls):
                if own[j]==i and abs(int(loc[j])-eidx)*1.5<90:continue     # own ribbon only counts if it is well along the track (closing a loop)
                v=pts[j]-p;dv=np.linalg.norm(v)
                if dv>1.0 and np.dot(v,t)/dv<0.5:continue
                if best is None or dv<best[0]:best=(dv,pts[j],zz[j]+0.015,0.4)
            for j in ekd.query_ball_point(p,Lb):
                v=Eall[j,:2]-p;dv=np.linalg.norm(v)
                if dv>1.0 and np.dot(v,t)/dv<0.5:continue
                if best is None or dv<best[0]:
                    inw=(E1[j//1 if j<len(E0) else j-len(E0),:2]-E0[j if j<len(E0) else j-len(E0),:2]);inw=inw/np.linalg.norm(inw)
                    if j>=len(E0):inw=-inw
                    best=(dv,Eall[j,:2]+inw*2.5,Eall[j,2]-0.03,0.8)
            if best is None:continue
            dv,q,zq,fl=best;nj+=1
            if dv<1.5 and fl==0.4:fl=0.0
            if dv>0.5:
                m=max(int(dv/1.5),1);ext=p+np.outer(np.linspace(0,1,m+1)[1:],q-p)
                xy=np.vstack([xy,ext]);z=np.r_[z,np.full(m,z[-1])];w=np.r_[w,np.full(m,w[-1])];cam=np.r_[cam,np.zeros(m)]
            s_end=_arc(xy)[::-1];s_end=s_end.max()-_arc(xy);s_end=_arc(xy)[-1]-_arc(xy)
            wb=sstep(1-s_end/Lb)
            z=z*(1-wb)+zq*wb;w=w*(1+fl*wb);cam=cam*(1-wb)
            xyb=xy.copy();xy=np.c_[gaussian_filter1d(xy[:,0],2.0,mode='nearest'),gaussian_filter1d(xy[:,1],2.0,mode='nearest')];xy[0]=xyb[0];xy[-1]=xyb[-1]      # smoothing must not pull the ends back
            if end==0:xy,z,w,cam=xy[::-1],z[::-1],w[::-1],cam[::-1]
            R['xy'],R['z'],R['w'],R['cam']=xy,z,w,cam
    print('junction ends joined:',nj)
PIT_ENTRY_ST=95;PIT_EXIT_ST=1150      # oval stations: entry leaves the track under turn 4 by the second tunnel, exit merges in turn 2
def _pit_connectors(rib,V):
    """Rebuild pit entrance / exit. Entry: leaves the oval's inner edge at PIT_ENTRY_ST (turn 4, by tunnel 2) and runs along the infield side of the track to the upstream
    end of pit road. Exit: leaves the downstream end of pit road and eases back onto the track at PIT_EXIT_ST (turn 2), arriving along the direction of travel.
    Travel direction = increasing station (counter-clockwise)."""
    byn={R['name']:R for R in rib}
    if 'pit_road_lane' not in byn:return
    lane=byn['pit_road_lane'];E1=V[:,-1,:];S=len(V);ekd=cKDTree(E1[:,:2])
    into=V[:,0,:2]-V[:,-1,:2];into/=np.linalg.norm(into,axis=1,keepdims=True)       # unit vector from the inner edge into the band
    for nm in ('pit_entrance','pit_exit'):
        if nm in byn:rib.remove(byn[nm])
    st=lambda p:int(ekd.query(p)[1])
    sa,sb=st(lane['xy'][0]),st(lane['xy'][-1])
    up,dn=(0,-1) if sa<sb else (-1,0)                                    # lane end indices: upstream / downstream
    wl=float(lane['w'][up]);into_band=0.65*wl+0.2
    def build(s0,s1,off0,off1,k_end):
        ss=np.arange(s0,s1+1,3) if s1>=s0 else np.arange(s0,s1-1,-3)
        if ss[-1]!=s1:ss=np.r_[ss,s1]
        t=(ss-s0)/max(abs(s1-s0),1)
        off=off0+(off1-off0)*sstep(t/k_end)
        P=E1[ss,:2]-into[ss]*off[:,None]                                  # off>0 = towards the infield, off<0 = into the band
        return P,ss
    # ---- entry
    L0=lane['xy'][up];sL=st(L0);offL=-float(np.dot(L0-E1[sL,:2],into[sL]))
    P,ss=build(PIT_ENTRY_ST,sL,-into_band,offL,0.25);P=np.vstack([P[:-1],L0])
    xy=np.c_[gaussian_filter1d(P[:,0],2.5,mode='nearest'),gaussian_filter1d(P[:,1],2.5,mode='nearest')];xy[0]=P[0];xy[-1]=L0
    s=_arc(xy);zq=E1[ss[0],2]-0.03;zl=lane['z'][up];tt=s/s[-1]
    z=np.r_[E1[ss[:-1],2]-0.03,zl]*(1-sstep(tt))+zl*sstep(tt)
    z=gaussian_filter1d(z,3,mode='nearest');z[0]=zq
    wd=np.full(len(xy),wl);wb=sstep(1-s/14.0);wd=wd*(1+0.3*wb)
    rib.append(dict(name='pit_entrance',surface='asphalt',region='pit',xy=xy,z=z,w=wd,cam=np.zeros(len(xy)),fixed=[True,True]))
    lane['fixed'][0 if up==0 else 1]=True
    print('pit_entrance: %.0f m, leaves oval at station %d, joins pit road at station %d'%(s[-1],PIT_ENTRY_ST,sL))
    # ---- exit
    L1=lane['xy'][dn];sD=st(L1);offD=-float(np.dot(L1-E1[sD,:2],into[sD]))
    P,ss=build(sD,PIT_EXIT_ST,offD,-into_band,0.7);P=np.vstack([L1,P[1:]])
    xy=np.c_[gaussian_filter1d(P[:,0],2.5,mode='nearest'),gaussian_filter1d(P[:,1],2.5,mode='nearest')];xy[0]=L1
    s=_arc(xy);zl=lane['z'][dn];zq=E1[ss[-1],2]-0.03;tt=s/s[-1]
    z=zl*(1-sstep(tt))+np.r_[zl,E1[ss[1:],2]-0.03]*sstep(tt);z=gaussian_filter1d(z,3,mode='nearest');z[-1]=zq
    wd=np.full(len(xy),wl);wb=sstep(1-(s[-1]-s)/14.0);wd=wd*(1+0.3*wb)
    rib.append(dict(name='pit_exit',surface='asphalt',region='pit',xy=xy,z=z,w=wd,cam=np.zeros(len(xy)),fixed=[True,True]))
    lane['fixed'][0 if dn==0 else 1]=True
    print('pit_exit: %.0f m, leaves pit road at station %d, merges into turn 2 at station %d'%(s[-1],sD,PIT_EXIT_ST))
def _dragway(rib,width=18.3):
    """one 60 ft wide strip replaces the two separate lane ribbons (a single, consistent surface)"""
    byn={R['name']:R for R in rib}
    if 'dragway_lane_A' not in byn or 'dragway_lane_B' not in byn:return
    A,B=byn['dragway_lane_A'],byn['dragway_lane_B'];n=len(A['xy']);t=np.linspace(0,1,n)
    def rs(R,k):
        a=_arc(R['xy']);a=a/a[-1];return np.c_[np.interp(t,a,R['xy'][:,0]),np.interp(t,a,R['xy'][:,1])],np.interp(t,a,R['z'])
    (xa,za),(xb,zb)=rs(A,0),rs(B,0)
    D=dict(name='dragway',surface='asphalt',region='dragway',xy=(xa+xb)/2,z=gaussian_filter1d((za+zb)/2,6,mode='nearest'),w=np.full(n,width),cam=np.zeros(n),fixed=[False,False])
    rib.remove(A);rib.remove(B);rib.append(D)
    # staging / approach pad before the start line (east end) and a link to the apron road, so the strip is reached over asphalt
    xy0=D['xy'];u=xy0[0]-xy0[6];u/=np.linalg.norm(u);m=int(70/1.5)+1;sp=xy0[0]+np.outer(np.linspace(1,0,m),u*70)
    z0=float(D['z'][0]);rib.append(dict(name='dragway_staging',surface='asphalt',region='dragway',xy=sp,z=np.full(m,z0),w=np.full(m,26.0),cam=np.zeros(m),fixed=[False,False]))
    if 'dragway_south_apron_road' in byn:
        ar=byn['dragway_south_apron_road'];e=-1 if np.hypot(*(ar['xy'][-1]-xy0[0]))<np.hypot(*(ar['xy'][0]-xy0[0])) else 0
        P0=ar['xy'][e];tr=ar['xy'][e]-ar['xy'][e-3 if e==-1 else 3];tr/=np.linalg.norm(tr)+1e-9;P3=xy0[0]+u*35;d=np.linalg.norm(P3-P0)
        lk=_bezier(P0,P0+tr*0.4*d,P3+(P0-P3)*0.0+np.array([-u[1],u[0]])*0,P3,1.5);s_=_arc(lk);zt=float(ar['z'][e])
        zz=zt*(1-sstep(s_/s_[-1]))+z0*sstep(s_/s_[-1]);rib.append(dict(name='dragway_approach',surface='asphalt',region='dragway',xy=lk,z=zz,w=np.full(len(lk),7.5),cam=np.zeros(len(lk)),fixed=[False,True]))
    if 'dragway_return_road' in byn:        # the return road's dead end 33 m north of the pad runs down into the paddock / staging area
        rr=byn['dragway_return_road'];e=-1 if np.hypot(*(rr['xy'][-1]-xy0[0]))<np.hypot(*(rr['xy'][0]-xy0[0])) else 0
        P0=rr['xy'][e];tr=rr['xy'][e]-rr['xy'][e-3 if e==-1 else 3];tr/=np.linalg.norm(tr)+1e-9;P3=xy0[0]+u*52+np.array([-u[1],u[0]])*(-1)*0+np.array([0,0.0])
        P3=np.array([P0[0]-4.0,xy0[0][1]+2.0]);lk=_bezier(P0,P0+tr*6.0,P3+np.array([0,16.0]),P3,1.5);s_=_arc(lk);zz=float(rr['z'][e])*(1-sstep(s_/s_[-1]))+z0*sstep(s_/s_[-1])
        rib.append(dict(name='dragway_paddock_link',surface='asphalt',region='dragway',xy=lk,z=zz,w=np.full(len(lk),8.0),cam=np.zeros(len(lk)),fixed=[False,True]))
def tunnels(Zorig,V):
    """plan both tunnels. returns list of dict(name,xy,floor,roof,top,covered,inband,zg)"""
    tr=cKDTree(V.reshape(-1,3)[:,:2]);Vz=V.reshape(-1,3)[:,2]
    band=Path(np.vstack([V[:,0,:2],V[::-1,-1,:2]]))
    out=[]
    for name,a,b in TUNNELS:
        A=np.array(a,float)*FT;B=np.array(b,float)*FT;u=(B-A)/np.linalg.norm(B-A)
        A=A-u*30;B=B+u*14;Ln=np.linalg.norm(B-A);s=np.arange(0,Ln,0.5);xy=A+np.outer(s,u)
        zg=zsamp(Zorig,xy[:,0],xy[:,1]);nl_=np.array([-u[1],u[0]])
        inb=band.contains_points(xy)|band.contains_points(xy+nl_*(TW/2+WT+0.5))|band.contains_points(xy-nl_*(TW/2+WT+0.5))   # walls inside the band count as under the track
        d,ix=tr.query(xy);top=np.where(inb,Vz[ix],zg)
        # the roof is flat (floor+TH) under the banking and the floor is set so the roof clears the track surface by 1.2 m
        zlow=float((top-1.9-TH)[inb].min()) if inb.any() else float(zg.min())
        g=0.11;i_in=np.nonzero(inb)[0];s0,s1=s[i_in[0]],s[i_in[-1]]
        f=zlow+g*np.maximum(np.maximum(s0-6-s,s-(s1+6)),0)
        f=np.minimum(f,zg-0.02);f=gaussian_filter1d(f,8,mode='nearest');f=np.minimum(f,zg-0.02)
        roof=f+TH
        cov=np.where(inb,True,gaussian_filter1d(zg,3)-(roof+WT+0.8)>=0.0)
        # remove short covered / open flickers (< 6 m)
        c=cov.copy();i=0
        while i<len(c):
            j=i
            while j<len(c) and c[j]==c[i]:j+=1
            if j-i<12 and i>0 and j<len(c):c[i:j]=c[i-1]
            i=j
        cov=c|inb
        out.append(dict(name=name,s=s,xy=xy,u=u,floor=f,roof=roof,top=top,covered=cov,inband=inb,zg=zg))
        print(name,'len %.0f m floor %.2f..%.2f covered %.0f%% in-band %d..%d'%(Ln,f.min(),f.max(),100*cov.mean(),i_in[0],i_in[-1]))
    return out
def _cover_pit(tun,rib):
    """where the pit entrance road crosses a tunnel it IS the tunnel roof: the tunnel is covered there, its roof top sits flush under the road surface"""
    pe=[R for R in rib if R['name']=='pit_entrance']
    if not pe:return
    R=pe[0];seg=_arc(R['xy']);k=np.arange(0,seg[-1]+0.01,0.5);C=np.c_[np.interp(k,seg,R['xy'][:,0]),np.interp(k,seg,R['xy'][:,1])];Zr=np.interp(k,seg,R['z']);W=np.interp(k,seg,R['w']);kd=cKDTree(C)
    for T in tun:
        d,i=kd.query(T['xy']);under=d<W[i]/2+0.4;T['under']=under
        if not under.any():continue
        f=T['floor'].copy();fn=Zr[i]-0.06-WT-TH;f[under]=np.minimum(f[under],fn[under]);f=np.where(under,f,np.minimum(f,T['zg']-0.02))
        # blend the lowered floor into the rest of the tunnel so it does not step
        g=gaussian_filter1d(f,3,mode='nearest');f=np.where(under,f,np.minimum(f,g+0.0));f=np.minimum(f,T['zg']-0.02+np.where(under,10,0))
        T['floor']=f;T['roof']=f+TH;T['covered']=T['covered']|under
        print(T['name'],'pit entrance is the roof over',int(under.sum()*0.5),'m')
def plan(Zorig,V):
    TUN=tunnels(Zorig,V);RIB=_raw_ribbons(Zorig,V);_dragway(RIB);_pit_connectors(RIB,V);_cover_pit(TUN,RIB);RIB+=_links(RIB,TUN);_junctions(RIB,V);return RIB,TUN
def carve_ribbons(Zt,rib):
    Zt=Zt.copy()
    for R in rib:
        xy=R['xy'];seg=_arc(xy);k=np.arange(0,seg[-1],0.5)
        px=np.interp(k,seg,xy[:,0]);py=np.interp(k,seg,xy[:,1]);pz=np.interp(k,seg,R['z']);pw=np.interp(k,seg,R['w']);pc=np.interp(k,seg,R['cam'])
        t=np.gradient(np.c_[px,py],axis=0);t/=np.linalg.norm(t,axis=1,keepdims=True)+1e-9
        wmax=pw.max()/2+CARVE_CORE+CARVE_BLEND+0.6
        i0=int(max(px.min()-wmax-X0,0));i1=int(min(px.max()+wmax-X0+1,N));j0=int(max(py.min()-wmax-Y0,0));j1=int(min(py.max()+wmax-Y0+1,N))
        gx,gy=np.meshgrid(X0+np.arange(i0,i1)+.5,Y0+np.arange(j0,j1)+.5)
        d,ix=cKDTree(np.c_[px,py]).query(np.c_[gx.ravel(),gy.ravel()])
        rel=np.c_[gx.ravel(),gy.ravel()]-np.c_[px,py][ix];lat=rel[:,0]*(-t[ix,1])+rel[:,1]*t[ix,0]
        hw=pw[ix]/2+CARVE_CORE;wt=np.clip(1-(d-hw)/CARVE_BLEND,0,1)
        wt=(wt*wt*(3-2*wt)).reshape(gx.shape)
        latc=np.clip(lat,-pw[ix]/2,pw[ix]/2);tz=(pz[ix]+pc[ix]*latc-CARVE_DROP).reshape(gx.shape)
        sub=Zt[j0:j1,i0:i1];Zt[j0:j1,i0:i1]=sub*(1-wt)+tz*wt
    return Zt
def carve_tunnels(Zt,tun):
    """tight trench just inside the outer faces of the tunnel walls; the cap mesh / walls hide it, so the terrain around stays natural"""
    Zt=Zt.copy()
    for T in tun:
        xy=T['xy'];f=T['floor'];cov=T['covered'];u=T['u'];nl=np.array([-u[1],u[0]])
        hw=TW/2+WT-0.1;bl=3.2;fade=9.0     # lateral blend (m) and end-of-trench fade (m): the terrain eases into the trench instead of dropping off a lip
        i0=int(max(xy[:,0].min()-(hw+bl+fade+2)-X0,0));i1=int(min(xy[:,0].max()+(hw+bl+fade+2)-X0+1,N));j0=int(max(xy[:,1].min()-(hw+bl+fade+2)-Y0,0));j1=int(min(xy[:,1].max()+(hw+bl+fade+2)-Y0+1,N))
        gx,gy=np.meshgrid(X0+np.arange(i0,i1)+.5,Y0+np.arange(j0,j1)+.5);P=np.c_[gx.ravel(),gy.ravel()]
        rel=P-xy[0];sa=rel@u;lat=rel@nl;si=np.clip(np.round(sa/0.5).astype(int),0,len(f)-1)
        Ln=T['s'][-1];ext=np.clip(1-np.maximum(np.maximum(-sa,sa-Ln),0)/fade,0,1);ext=ext*ext*(3-2*ext)        # 1 inside, fading to 0 over `fade` m past each end
        fl=f[si];cv=cov[si]
        tgt=np.where(cv,fl-0.8,fl-0.3)
        al=np.abs(lat);lt=np.clip(1-(al-hw)/bl,0,1);lt=np.where(al<=hw,1.0,lt*lt*(3-2*lt))
        wt=(lt*ext).reshape(gx.shape)
        sub=Zt[j0:j1,i0:i1];tz=tgt.reshape(gx.shape)
        Zt[j0:j1,i0:i1]=np.where(wt>0,np.minimum(sub,sub*(1-wt)+tz*wt),sub)
    return Zt
