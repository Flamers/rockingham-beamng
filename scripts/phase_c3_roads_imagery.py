"""Phase C5: road network from the 2 ft orthophoto mosaic (ridge filter -> skeleton -> graph). Run from data/ortho."""
import numpy as np, json
from scipy import ndimage as ndi
from skimage.filters import sato
from skimage.morphology import skeletonize, remove_small_objects
from skimage.color import rgb2hsv
from skan import Skeleton, summarize
mos=np.load('mosaic_2ft.npy');H,W=mos.shape[:2]
ds=2   # -> 4 ft/px
small=mos[::ds,::ds].astype(np.float32)/255
hsv=rgb2hsv(small);S,V=hsv[...,1],hsv[...,2];Rr,Gg,Bb=small[...,0],small[...,1],small[...,2]
gray=small.mean(2)
veg=((Gg-Rr)>0.015)|(V<0.22)|((Bb-Rr)>0.06)         # green/shadow/water
veg=ndi.binary_dilation(veg,iterations=1)
g=ndi.gaussian_filter(gray,0.8)
ridge=np.maximum(sato(g,sigmas=[2,3,4,6],black_ridges=False),sato(g,sigmas=[2,3,4,6],black_ridges=True))
ridge[veg]*=0.2
thr=np.percentile(ridge,92)
m=ridge>thr
m=ndi.binary_closing(m,iterations=1);m=remove_small_objects(m,max_size=150)
sk=skeletonize(m)
def prune(sk,minlen=12):
    for _ in range(3):
        s=Skeleton(sk,spacing=1);t=summarize(s,separator='_')
        bad=t[(t['branch_type']==1)&(t['branch_distance']<minlen)]
        if len(bad)==0:break
        deg=ndi.convolve(sk.astype(int),np.ones((3,3)),mode='constant')-1
        for i in bad.index:
            for r,c in s.path_coordinates(i):
                if deg[int(r),int(c)]<=2:sk[int(r),int(c)]=False
        sk=skeletonize(sk)
    return sk
sk=prune(sk,10);sk=remove_small_objects(sk,max_size=60,connectivity=2)
dist=ndi.distance_transform_edt(m)*4.0
s=Skeleton(sk,spacing=1);t=summarize(s,separator='_')
paths=[]
for i in t.index:
    c=s.path_coordinates(i);L=len(c)*4.0
    if L<160:continue
    r_,c_=c[:,0].astype(int),c[:,1].astype(int)
    x=-7200+(c_*ds*2+2)+0.0;y=3800-(r_*ds*2+2)         # local ft, (px*4ft)
    x=-7200+(c_+.5)*4.0;y=3800-(r_+.5)*4.0
    paths.append(dict(x=x.tolist(),y=y.tolist(),length_ft=float(L),width_ft=float(2*np.median(dist[r_,c_])),sat=float(np.median(S[r_,c_])),val=float(np.median(V[r_,c_])),ridge=float(np.median(ridge[r_,c_]))))
json.dump(paths,open('../../build/roads_imagery_raw.json','w'))
print(len(paths),'paths; total ft',sum(p['length_ft'] for p in paths))
np.save('ridge_4ft.npy',ridge.astype('f4'))
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(26,15));ax.imshow(mos[::4,::4],extent=[-7200,5600,-3800,3800])
for k,p in enumerate(paths):ax.plot(p['x'],p['y'],'-',color='r' if p['sat']<0.14 else 'yellow',lw=1)
ax.set_xlim(-7200,5600);ax.set_ylim(-3800,3800);plt.tight_layout();plt.savefig('../../build/roads_imagery_raw.png',dpi=45)
