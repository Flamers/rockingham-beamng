"""Phase C6: public paved roads from LiDAR class 11 (road surface), all tiles. Run from data/."""
import laspy,glob,numpy as np,json
from scipy import ndimage as ndi
from skimage.morphology import skeletonize,remove_small_objects
from skan import Skeleton,summarize
FT=0.3048006096;OX,OY=1817120.,446211.
x0,x1,y0,y1=-7200.,5600.,-3800.,3800.;res=4.0;W=int((x1-x0)/res);H=int((y1-y0)/res)
cnt=np.zeros((H,W),np.int32)
for f in sorted(glob.glob('las_extracted/*.las')):
    r=laspy.LasReader(open(f,'rb'))
    for pts in r.chunk_iterator(3_000_000):
        m=np.asarray(pts.classification)==11
        if not m.any():continue
        x=np.asarray(pts.x)[m]-OX;y=np.asarray(pts.y)[m]-OY;ix=((x-x0)/res).astype(int);iy=((y-y0)/res).astype(int);k=(ix>=0)&(ix<W)&(iy>=0)&(iy<H)
        np.add.at(cnt,(iy[k],ix[k]),1)
np.save('../build/class11_4ft.npy',cnt)
m=ndi.binary_closing(cnt>=2,iterations=2);m=remove_small_objects(m,max_size=60)
print('class11 px',m.sum(),'area acres',m.sum()*16/43560)
sk=skeletonize(m);dist=ndi.distance_transform_edt(m)*res
def prune(sk,ml=10):
    for _ in range(3):
        s=Skeleton(sk,spacing=1);t=summarize(s,separator='_');bad=t[(t['branch_type']==1)&(t['branch_distance']<ml)]
        if len(bad)==0:break
        deg=ndi.convolve(sk.astype(int),np.ones((3,3)),mode='constant')-1
        for i in bad.index:
            for r_,c_ in s.path_coordinates(i):
                if deg[int(r_),int(c_)]<=2:sk[int(r_),int(c_)]=False
        sk=skeletonize(sk)
    return sk
sk=prune(sk,12);sk=remove_small_objects(sk,max_size=40,connectivity=2)
s=Skeleton(sk,spacing=1);t=summarize(s,separator='_');out=[]
for i in t.index:
    c=s.path_coordinates(i);L=len(c)*res
    if L<100:continue
    r_,c_=c[:,0].astype(int),c[:,1].astype(int)
    out.append(dict(x=(x0+(c_+.5)*res).tolist(),y=(y0+(r_+.5)*res).tolist(),length_ft=float(L),width_ft=float(2*np.median(dist[r_,c_]))))
json.dump(out,open('../build/roads_class11.json','w'))
print(len(out),'paths',sum(p['length_ft'] for p in out),'ft')
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(26,15));ax.imshow(np.load('ortho/mosaic_2ft.npy')[::4,::4],extent=[x0,x1,y0,y1])
for k,p in enumerate(out):ax.plot(p['x'],p['y'],'-',color='r',lw=1.2);ax.text(p['x'][len(p['x'])//2],p['y'][len(p['x'])//2],str(k),color='yellow',fontsize=7)
ax.set_xlim(x0,x1);ax.set_ylim(y0,y1);plt.tight_layout();plt.savefig('../build/roads_class11.png',dpi=45)
