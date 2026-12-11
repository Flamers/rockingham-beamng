"""Phase D2: wall polylines (short tracks, dragway) by skeletonising class-1 returns 1.5-6 ft above ground. Run from data/."""
import numpy as np,json
from scipy import ndimage as ndi
from skimage.morphology import skeletonize,remove_small_objects
from skan import Skeleton,summarize
w=np.load('class1_all.npz');m=(w['c']==1)&(w['hag']>1.5)&(w['hag']<6)
x,y,h=w['x'][m],w['y'][m],w['hag'][m]
REG={'dragway':(-4200,-500,1650,1900),'short_tracks':(-700,1200,-1750,-850)}
out=[]
for name,(x0,x1,y0,y1) in REG.items():
    res=2.0;W=int((x1-x0)/res);H=int((y1-y0)/res)
    k=(x>=x0)&(x<x1)&(y>=y0)&(y<y1)
    r=np.zeros((H,W),bool);r[((y[k]-y0)/res).astype(int),((x[k]-x0)/res).astype(int)]=True
    r=ndi.binary_closing(r,structure=np.ones((3,3)),iterations=3)
    r=remove_small_objects(r,max_size=40);sk=skeletonize(r)
    s=Skeleton(sk,spacing=1);t=summarize(s,separator='_')
    for i in t.index:
        c=s.path_coordinates(i);L=len(c)*res
        if L<120:continue
        p=np.c_[x0+(c[:,1]+.5)*res,y0+(c[:,0]+.5)*res]
        out.append(dict(region=name,x=p[:,0].tolist(),y=p[:,1].tolist(),length_ft=float(L)))
json.dump(out,open('../build/walls_skel.json','w'));print(len(out),sum(o['length_ft'] for o in out))
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
mos=np.load('ortho/mosaic_2ft.npy')
for nm,(x0,x1,y0,y1) in {'drag':(-4300,-400,1500,2000),'short':(-800,1300,-1850,-800)}.items():
    c=mos[int((3800-y1)/2):int((3800-y0)/2),int((x0+7200)/2):int((x1+7200)/2)]
    fig,ax=plt.subplots(figsize=(24,24*(y1-y0)/(x1-x0)));ax.imshow(c,extent=[x0,x1,y0,y1])
    for k,o in enumerate(out):ax.plot(o['x'],o['y'],'-',color='red',lw=1.5);ax.text(o['x'][0],o['y'][0],str(k),color='yellow',fontsize=9)
    ax.set_xlim(x0,x1);ax.set_ylim(y0,y1);plt.tight_layout();plt.savefig(f'../build/walls_{nm}.png',dpi=40);plt.close()
