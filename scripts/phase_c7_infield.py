"""Phase C7: re-trace the infield road course from the 2 ft orthophoto as ONE connected network (the old trace was 7 disconnected fragments with 30-60 m gaps).
dark asphalt mask -> skeleton -> graph edges (shared junction nodes) -> smoothed centre lines + widths -> spliced into roads.json / roads_meta.json.
Run from data/. Idempotent: the original roads.json is kept as roads_pre_infield.json and always used as the base."""
import numpy as np,json,os,shutil
from PIL import Image
from scipy import ndimage as ndi
from scipy.ndimage import gaussian_filter1d,map_coordinates
from skimage.morphology import skeletonize,remove_small_objects
from matplotlib.path import Path
FT=0.3048006096;L='../build/levels/rockingham/'
if not os.path.exists('roads_pre_infield.json'):
    shutil.copy(L+'roads.json','roads_pre_infield.json');shutil.copy(L+'roads_meta.json','roads_meta_pre_infield.json')
roads=json.load(open('roads_pre_infield.json'));meta=json.load(open('roads_meta_pre_infield.json'))
mos=np.load('ortho/mosaic_2ft.npy',mmap_mode='r');V=np.load('../build/oval_mesh_data.npz')['V']
Zo=np.load('../build/terrain4096_z_orig.npy').astype('f8');X0=-2348.0;Y0=-2048.0
def w2p(x,y):return ((x/FT+7200)/2,(3800-y/FT)/2)
def p2w(c,r):return ((c*2-7200)*FT,(3800-r*2)*FT)
x0,x1,y0,y1=-330,330,-200,140
c0,r1=[int(v) for v in w2p(x0,y0)];c1,r0=[int(v) for v in w2p(x1,y1)]
sub=np.asarray(mos[r0:r1,c0:c1]).astype('f4')/255.;H,W=sub.shape[:2]
Vv=sub.max(2);Sa=(Vv-sub.min(2))/np.maximum(Vv,1e-3)
E=V[:,-1,:2];inn=Path(np.array([(w2p(x,y)[0]-c0,w2p(x,y)[1]-r0) for x,y in E]))
gx,gy=np.meshgrid(np.arange(W),np.arange(H));inside=inn.contains_points(np.c_[gx.ravel(),gy.ravel()]).reshape(H,W)
inside=ndi.binary_erosion(inside,iterations=5)                  # keep right up to the oval apron so the course can join it
dark=(Vv<0.60)&(Sa<0.13)&inside
# region of interest: the course lies south of the pit/garage area; north of row 195 is parking, garages and pit pavement
roi=np.zeros_like(dark);roi[195:470,60:1030]=True
dark&=roi
dark=ndi.binary_opening(dark,iterations=1);dark=ndi.binary_closing(dark,iterations=2)
dark=remove_small_objects(dark,350)
dist=ndi.distance_transform_edt(dark)
sk=skeletonize(dark)
# ---- graph: nodes = junction (>=3 nbrs) / end (1 nbr) pixels, edges = pixel paths between them
nb=ndi.convolve(sk.astype(int),np.ones((3,3),int),mode='constant')-1;nb=nb*sk
junc=sk&(nb>=3);ends=sk&(nb==1)
jl,nj=ndi.label(ndi.binary_dilation(junc,structure=np.ones((3,3))));
node_of={};nodes=[]
for k in range(1,nj+1):
    ys,xs=np.nonzero((jl==k)&sk);c=(xs.mean(),ys.mean());nodes.append(c)
    for y,x in zip(ys,xs):node_of[(y,x)]=len(nodes)-1
for y,x in zip(*np.nonzero(ends)):nodes.append((x,y));node_of[(y,x)]=len(nodes)-1
nbrs=lambda y,x:[(y+dy,x+dx) for dy in (-1,0,1) for dx in (-1,0,1) if (dy or dx) and 0<=y+dy<H and 0<=x+dx<W and sk[y+dy,x+dx]]
seen=set();edges=[]
for (y,x),nid in list(node_of.items()):
    for n in nbrs(y,x):
        if n in node_of and node_of[n]==nid:continue
        if (n in seen) :continue
        path=[(y,x),n];seen.add(n);prev=(y,x);cur=n;end=node_of.get(cur)
        while end is None:
            nx_=[q for q in nbrs(*cur) if q!=prev and q not in seen]
            if not nx_:break
            # prefer a node pixel, else continue
            nxt=[q for q in nx_ if q in node_of]
            nxt=nxt[0] if nxt else nx_[0]
            prev=cur;cur=nxt;seen.add(cur);path.append(cur);end=node_of.get(cur)
        if end is None:continue
        edges.append((nid,end,path))
print('skeleton nodes',len(nodes),'edges',len(edges))
# ---- convert, prune short spurs (end nodes only), smooth
deg=np.zeros(len(nodes),int)
for a,b,_ in edges:deg[a]+=1;deg[b]+=1
out=[]
for a,b,pth in edges:
    P=np.array([(x,y) for y,x in pth],float);ln=len(P)
    if ln<8 or (ln<30 and (deg[a]==1 or deg[b]==1)):continue          # < ~60 ft spur: skeleton noise
    P[0]=nodes[a];P[-1]=nodes[b]
    w=np.array([dist[y,x] for y,x in pth])*2*2*FT                      # 2 ft px, full width in m
    w=gaussian_filter1d(w,12,mode='nearest')
    S=np.c_[gaussian_filter1d(P[:,0],4,mode='nearest'),gaussian_filter1d(P[:,1],4,mode='nearest')]
    S[0]=P[0];S[-1]=P[-1]
    # resample at 2 m
    seg=np.r_[0,np.cumsum(np.hypot(*np.diff(S,axis=0).T))]*2*FT;k=np.unique(np.r_[np.arange(0,seg[-1],2.0),seg[-1]])
    xs=np.interp(k,seg,S[:,0]);ys=np.interp(k,seg,S[:,1]);ww=np.interp(k,seg,w)
    wx,wy=p2w(xs+c0,ys+r0)
    out.append(dict(a=a,b=b,x=np.array(wx),y=np.array(wy),w=np.clip(ww,5.0,8.5)))
# ---- drop tiny loops (a wide dark blob skeletonises to two parallel edges between the same nodes): keep the shorter
elen=lambda e:float(np.hypot(np.diff(e['x']),np.diff(e['y'])).sum())
grp={}
for e in out:grp.setdefault((min(e['a'],e['b']),max(e['a'],e['b'])),[]).append(e)
drop=set()
for k,v in grp.items():
    if len(v)>1 and all(elen(e)<45 for e in v):
        v=sorted(v,key=elen)
        for e in v[1:]:drop.add(id(e))
out=[e for e in out if id(e) not in drop];print('tiny loops removed',len(drop))
# ---- bridge dangling ends to the nearest road ahead of them (gaps where the mask broke on paler asphalt)
from scipy.spatial import cKDTree
def bridge_pass():
    cnt={}
    for e in out:
        for nid in (e['a'],e['b']):cnt[nid]=cnt.get(nid,0)+1
    pts=[];own=[]
    for i,e in enumerate(out):
        for x,y in zip(e['x'],e['y']):pts.append((x,y));own.append(i)
    Eg=V[:,-1,:2]+(V[:,0,:2]-V[:,-1,:2])/np.linalg.norm(V[:,0,:2]-V[:,-1,:2],axis=1,keepdims=True)*0.5     # inner edge of the oval, nudged into the band
    ekd=cKDTree(Eg)
    pts=np.array(pts);own=np.array(own);kd=cKDTree(pts);added=[]
    for i,e in enumerate(out):
        for end,nid in ((0,e['a']),(-1,e['b'])):
            if cnt[nid]!=1:continue
            p=np.array([e['x'][end],e['y'][end]]);q=np.array([e['x'][end-3 if end==0 else -4],e['y'][end-3 if end==0 else -4]]) if False else None
            j0=3 if end==0 else -4;t=p-np.array([e['x'][j0],e['y'][j0]]);t/=np.linalg.norm(t)+1e-9
            best=None
            for j in kd.query_ball_point(p,55.0):
                if own[j]==i:continue
                v=pts[j]-p;dv=np.linalg.norm(v)
                if dv<1.0:continue
                c=np.dot(v,t)/dv
                if c<(0.5 if dv<25 else 0.85):continue
                if best is None or dv<best[0]:best=(dv,pts[j])
            for j in ekd.query_ball_point(p,75.0):
                v=Eg[j]-p;dv=np.linalg.norm(v)
                if dv<1.0 or np.dot(v,t)/dv<0.9:continue
                if best is None or dv<best[0]-8:best=(dv,Eg[j])         # prefer the oval only if clearly nearer than another road
            if best is not None:
                dv,q=best;n=max(int(dv/2),1);tt=np.linspace(0,1,n+1)
                bx=p[0]+(q[0]-p[0])*tt;by=p[1]+(q[1]-p[1])*tt
                added.append(dict(a=nid,b=-1-len(added)-1000*nid,x=bx,y=by,w=np.full(n+1,float(np.median(e['w'])))))
                print('  bridge %.0f m from end of edge %d'%(dv,i))
    return added
br=bridge_pass()
# the two ends of a gap each bridge towards the other: keep one bridge per pair
keepb=[]
for e in br:
    if any(np.hypot(e['x'][0]-f['x'][-1],e['y'][0]-f['y'][-1])<4 and np.hypot(e['x'][-1]-f['x'][0],e['y'][-1]-f['y'][0])<4 for f in keepb):continue
    keepb.append(e)
print('bridges',len(br),'->',len(keepb));br=keepb
out+=br
# snap junction positions to ONE world point per node so connected edges share the exact vertex
npos={}
for e in out:
    for end,nid in ((0,e['a']),(-1,e['b'])):npos.setdefault(nid,[]).append((e['x'][end],e['y'][end]))
npos={k:np.mean(v,0) for k,v in npos.items()}
for e in out:
    e['x'][0],e['y'][0]=npos[e['a']];e['x'][-1],e['y'][-1]=npos[e['b']]
nw={}
for e in out:
    nw.setdefault(e['a'],[]).append(e['w'][0]);nw.setdefault(e['b'],[]).append(e['w'][-1])
for e in out:
    n=len(e['w']);b=np.clip(1-np.arange(n)/6.0,0,1);e['w']=e['w']*(1-b)+np.mean(nw[e['a']])*b
    b=np.clip(1-(n-1-np.arange(n))/6.0,0,1);e['w']=e['w']*(1-b)+np.mean(nw[e['b']])*b
# ---- splice into roads.json
keep=[(r,m) for r,m in zip(roads,meta) if m['region']!='infield_course']
roads2=[r for r,_ in keep];meta2=[m for _,m in keep]
zs=lambda x,y:float(map_coordinates(Zo,[[y-Y0-.5],[x-X0-.5]],order=1,mode='nearest')[0])
for i,e in enumerate(out):
    nodes_=[[round(float(x),3),round(float(y),3),round(zs(x,y),3),round(float(w),2)] for x,y,w in zip(e['x'],e['y'],e['w'])]
    ln=float(np.hypot(np.diff(e['x']),np.diff(e['y'])).sum())
    roads2.append(nodes_);meta2.append(dict(index=len(meta2),name='infield_course_%02d'%i,region='infield_course',confidence='skeleton of dark asphalt in 2 ft orthophoto (connected network)',length_m=round(ln,1),width_m=round(float(np.median(e['w'])),1),nodes=len(nodes_),surface='asphalt',drivable=True))
for i,m in enumerate(meta2):m['index']=i
json.dump(roads2,open(L+'roads.json','w'));json.dump(meta2,open(L+'roads_meta.json','w'),indent=1)
print('infield edges',len(out),'total length %.0f m'%sum(np.hypot(np.diff(e['x']),np.diff(e['y'])).sum() for e in out),'widths m',[round(float(np.median(e['w'])),1) for e in out])
# ---- preview
from PIL import ImageDraw
im=Image.fromarray((sub*255).astype('u1')).resize((W*2,H*2));d=ImageDraw.Draw(im)
for e in out:
    pts=[(((x/FT+7200)/2-c0)*2,((3800-y/FT)/2-r0)*2) for x,y in zip(e['x'],e['y'])];d.line(pts,fill=(255,0,0),width=2)
for nid,p in npos.items():
    c,r=(p[0]/FT+7200)/2-c0,(3800-p[1]/FT)/2-r0;d.ellipse([c*2-4,r*2-4,c*2+4,r*2+4],outline=(255,255,0))
im.save('../build/infield_trace_preview.png')
