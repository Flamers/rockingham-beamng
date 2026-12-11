"""Phase C7: waypoint-guided road tracing on the orthophoto (min-cost path over a 'roadness' raster). Run from data/ortho."""
import numpy as np, json
from scipy import ndimage as ndi
from skimage.color import rgb2hsv
from skimage.graph import route_through_array
mos=np.load('mosaic_2ft.npy');ds=2;res=4.0;x0,ytop=-7200.,3800.
small=mos[::ds,::ds].astype(np.float32)/255;hsv=rgb2hsv(small);S,V=hsv[...,1],hsv[...,2]
Sg=ndi.gaussian_filter(S,0.8);Vg=ndi.gaussian_filter(V,0.8)
bgS=ndi.uniform_filter(Sg,25);bgV=ndi.uniform_filter(Vg,25)
rough=np.sqrt(np.maximum(ndi.uniform_filter(Vg**2,5)-ndi.uniform_filter(Vg,5)**2,0))
road=np.clip(bgS-Sg,0,0.3)/0.3+0.35*np.clip(np.abs(Vg-bgV),0,0.15)/0.15-1.5*rough
road=np.clip(road,0,None)
cost=1.0/(0.05+road)
def pix(x,y):return int((ytop-y)/res),int((x-x0)/res)
def trace(wps,pad=60):
    out=[]
    for a,b in zip(wps[:-1],wps[1:]):
        (r1,c1),(r2,c2)=pix(*a),pix(*b);rm,cm=max(min(r1,r2)-pad,0),max(min(c1,c2)-pad,0);rM,cM=max(r1,r2)+pad,max(c1,c2)+pad
        sub=cost[rm:rM,cm:cM];p,_=route_through_array(sub,(r1-rm,c1-cm),(r2-rm,c2-cm),fully_connected=True,geometric=True)
        p=np.array(p)+[rm,cm];out+= [(x0+(c+.5)*res,ytop-(r+.5)*res) for r,c in p]
    return np.array(out)
ROADS=json.load(open('../../scripts/road_waypoints.json'))
res_out=[]
for name,d in ROADS.items():
    pts=trace([tuple(w) for w in d['waypoints']])
    # smooth
    from scipy.ndimage import gaussian_filter1d
    t=np.r_[0,np.cumsum(np.hypot(*np.diff(pts,axis=0).T))];n=max(int(t[-1]/20),3);tt=np.linspace(0,t[-1],n)
    x=np.interp(tt,t,pts[:,0]);y=np.interp(tt,t,pts[:,1]);x=gaussian_filter1d(x,2,mode='nearest');y=gaussian_filter1d(y,2,mode='nearest')
    res_out.append(dict(name=name,x=x.tolist(),y=y.tolist(),width_ft=d['width_ft'],surface=d['surface'],length_ft=float(t[-1])))
json.dump(res_out,open('../../build/roads_snapped.json','w'))
print(len(res_out),'roads',sum(r['length_ft'] for r in res_out),'ft')
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
for nm,(x1,y1,x2,y2) in {'snap_A':(-2700,-2300,2700,900),'snap_B':(-2700,850,300,2700)}.items():
    c=mos[int((3800-y2)/2):int((3800-y1)/2),int((x1+7200)/2):int((x2+7200)/2)]
    fig,ax=plt.subplots(figsize=(22,22*(y2-y1)/(x2-x1)));ax.imshow(c,extent=[x1,x2,y1,y2])
    for r in res_out:ax.plot(r['x'],r['y'],'-',color='cyan' if r['surface']!='dirt' else 'magenta',lw=1.4)
    ax.set_xlim(x1,x2);ax.set_ylim(y1,y2);plt.tight_layout();plt.savefig(f'../../build/{nm}.png',dpi=42);plt.close()
