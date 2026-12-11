"""Phase C2: per-facility centrelines. Run from data/. Writes ../build/roads_regions.json (local ft) and overlay png."""
import numpy as np, json
from scipy import ndimage as ndi
from skimage.morphology import skeletonize, remove_small_objects, disk
from skan import Skeleton, summarize
from scipy.interpolate import splprep, splev
res=3.0;N=1600;x0=-2400
g=np.load('intensity_3ft_wide.npy');f=ndi.gaussian_filter(np.nan_to_num(g,nan=60000),1.0)
asph=ndi.binary_opening(f<46500,iterations=1)
dist=ndi.distance_transform_edt(asph)*res
def box(x1,y1,x2,y2):
    m=np.zeros((N,N),bool);m[int((y1-x0)/res):int((y2-x0)/res),int((x1-x0)/res):int((x2-x0)/res)]=True;return m
def prune(sk,minlen):
    for _ in range(4):
        s=Skeleton(sk,spacing=1);t=summarize(s,separator='_')
        bad=t[(t['branch_type']==1)&(t['branch_distance']<minlen/res)]
        if len(bad)==0:break
        for i in bad.index:
            c=s.path_coordinates(i);deg=ndi.convolve(sk.astype(int),np.ones((3,3)),mode='constant')-1
            for r,cc in c:
                if deg[int(r),int(cc)]<=2:sk[int(r),int(cc)]=False
        sk=skeletonize(sk)
    return sk
def extract(mask,name,pad_open=None,minlen=60,minpath=120):
    m=mask&asph
    if pad_open:
        pads=ndi.binary_dilation(ndi.binary_opening(m,structure=disk(pad_open)),iterations=2);m=m&~pads
    m=ndi.binary_opening(m,iterations=1);m=remove_small_objects(m,max_size=100)
    sk=prune(skeletonize(m),minlen);sk=remove_small_objects(sk,max_size=int(minpath/res),connectivity=2)
    out=[]
    if sk.sum()==0:return out
    s=Skeleton(sk,spacing=1);t=summarize(s,separator='_')
    for i in t.index:
        c=s.path_coordinates(i);xs=x0+(c[:,1]+.5)*res;ys=x0+(c[:,0]+.5)*res
        L=np.sum(np.hypot(np.diff(xs),np.diff(ys)))
        if L<40:continue
        hw=dist[c[:,0].astype(int),c[:,1].astype(int)]
        # smooth
        if len(xs)>8:
            tck,_=splprep([xs,ys],s=len(xs)*4.0);u=np.linspace(0,1,max(int(L/20),4));xs,ys=splev(u,tck)
        out.append(dict(region=name,x=[float(a) for a in xs],y=[float(a) for a in ys],width_ft=float(2*np.median(hw)),length_ft=float(L)))
    return out
R=[]
R+=extract(box(-700,-350,820,42),'infield_course',pad_open=None,minlen=60,minpath=200)
R+=extract(box(-720,40,880,470),'pit_garage',pad_open=8,minlen=50,minpath=150)
R+=extract(box(-700,-1560,720,-940),'south_short_tracks',pad_open=None,minlen=60,minpath=200)
R+=extract(box(-700,-960,720,-540),'south_apron',pad_open=9,minlen=50,minpath=150)
json.dump(R,open('../build/roads_regions.json','w'))
from collections import Counter
print(Counter(r['region'] for r in R),'total ft',sum(r['length_ft'] for r in R))
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(24,26))
ax.imshow(f,origin='lower',extent=[-2400,2400,-2400,2400],cmap='gray',vmin=36000,vmax=58000,alpha=.8)
col={'infield_course':'r','pit_garage':'y','south_short_tracks':'c','south_apron':'m'}
for k,r in enumerate(R):ax.plot(r['x'],r['y'],'-',color=col[r['region']],lw=2);ax.text(r['x'][len(r['x'])//2],r['y'][len(r['x'])//2],str(k),color='lime',fontsize=7)
ax.set_xlim(-800,1000);ax.set_ylim(-1600,500);ax.set_aspect('equal');ax.grid(alpha=.3);plt.tight_layout();plt.savefig('../build/roads_regions.png',dpi=40)
