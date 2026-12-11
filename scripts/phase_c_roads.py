"""Phase C1: road centrelines from the LiDAR-intensity asphalt mask. Run from data/. Output: ../build/roads_raw.json (local ft)."""
import numpy as np, json
from scipy import ndimage as ndi
from skimage.morphology import skeletonize, remove_small_objects, disk, binary_opening
from skan import Skeleton, summarize
from PIL import Image, ImageDraw
res=3.0;N=1600;x0=-2400;FT=0.3048006096
g=np.load('intensity_3ft_wide.npy')
f=ndi.gaussian_filter(np.nan_to_num(g,nan=60000),1.0)
asph=f<46500
asph=ndi.binary_opening(asph,iterations=1);asph=remove_small_objects(asph,max_size=150)
# remove oval band footprint (mesh) + 10 ft
M=np.load('../build/oval_mesh_data.npz');V=M['V']/FT
img=Image.new('L',(N,N),0);dr=ImageDraw.Draw(img)
tp=lambda p:[((v[0]-x0)/res,(v[1]-x0)/res) for v in p]
dr.polygon(tp(V[:,0]),fill=255);dr.polygon(tp(V[:,-1]),fill=0)
foot=ndi.binary_dilation(np.array(img)>0,iterations=4)
# also the inner flat apron beyond toe: exclude 40 ft inward band by dilating polygon of inner edge
img2=Image.new('L',(N,N),0);ImageDraw.Draw(img2).polygon(tp(V[:,-1]),fill=255)
inner_apron=ndi.binary_dilation(np.array(img2)>0,iterations=1)&~ndi.binary_erosion(np.array(img2)>0,iterations=14)
# pads: wide blobs (width > 54 ft)
pads=ndi.binary_dilation(ndi.binary_opening(asph,structure=disk(9)),iterations=3)
roads=asph&~foot&~inner_apron&~pads
roads=ndi.binary_opening(roads,iterations=1);roads=remove_small_objects(roads,max_size=120)
dist=ndi.distance_transform_edt(asph)*res                      # half-width incl. pads
sk=skeletonize(roads)
# iterative spur pruning
def prune(sk,minlen_px):
    for _ in range(3):
        s=Skeleton(sk,spacing=1);t=summarize(s,separator='_')
        # branch types: 0 endpoint-endpoint, 1 junction-endpoint, 2 junction-junction, 3 isolated cycle
        bad=t[(t['branch_type']==1)&(t['branch_distance']<minlen_px)]
        if len(bad)==0:break
        for i in bad.index:
            for p in s.path_coordinates(i)[:-1] if False else s.path_coordinates(i):
                pass
            c=s.path_coordinates(i)
            # keep the junction pixel: remove all but the end that is a junction (degree>2)
            deg=ndi.convolve(sk.astype(int),np.ones((3,3)),mode='constant')-1
            for r,cc in c:
                if deg[int(r),int(cc)]<=2: sk[int(r),int(cc)]=False
        sk=skeletonize(sk)
    return sk
sk=prune(sk,int(60/res))
sk=remove_small_objects(sk,max_size=int(250/res),connectivity=2)
s=Skeleton(sk,spacing=1);t=summarize(s,separator='_')
paths=[]
for i in t.index:
    c=s.path_coordinates(i)                                    # (row,col)
    xs=x0+(c[:,1]+.5)*res;ys=x0+(c[:,0]+.5)*res
    hw=dist[c[:,0].astype(int),c[:,1].astype(int)]
    L=np.sum(np.hypot(np.diff(xs),np.diff(ys)))
    if L<45:continue
    paths.append(dict(x=xs.tolist(),y=ys.tolist(),width_ft=float(2*np.median(hw)),length_ft=float(L),btype=int(t.loc[i,'branch_type'])))
json.dump(paths,open('../build/roads_raw.json','w'))
np.save('../build/roads_mask.npy',roads)
print(len(paths),'branches;total length ft',sum(p['length_ft'] for p in paths),'median width',np.median([p['width_ft'] for p in paths]))
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(22,22));ax.imshow(roads,origin='lower',extent=[x0,-x0,x0,-x0],cmap='gray_r',alpha=.25)
cm=plt.cm.jet
for k,p in enumerate(paths):ax.plot(p['x'],p['y'],'-',color=cm(min(p['width_ft']/60,1)),lw=1.6)
for k,p in enumerate(paths):ax.text(p['x'][len(p['x'])//2],p['y'][len(p['x'])//2],str(k),fontsize=6)
ax.set_xlim(-2400,2400);ax.set_ylim(-2300,2400);ax.set_aspect('equal');plt.tight_layout();plt.savefig('../build/roads_raw.png',dpi=40)
