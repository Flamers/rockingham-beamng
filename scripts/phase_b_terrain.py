"""Phase B1: terrain heightmap (16-bit PNG) + masks from the Phase A DEM. Run from data/ dir.
World frame: x east, y north, metres, origin = local origin (1817120,446211 ftUS); z = NAVD88 metres.
Terrain: 2048x2048 px, 1 m/px, centred on origin -> covers x,y in [-1024,1024]. Data valid to +-731.5 m; outside is edge-extended."""
import numpy as np, json
from scipy import ndimage as ndi
from PIL import Image
FT=0.3048006096
dem=np.load('dem_3ft_wide.npy')*FT            # z metres; grid 3 ft, x0=y0=-2400 ft
valid=np.ones_like(dem,bool)
N=2048;res=1.0
xs=(np.arange(N)+.5-N/2)*res;X,Y=np.meshgrid(xs,xs)   # metres, row = y ascending (south->north)
gi=(X/FT+2400)/3.0-0.5;gj=(Y/FT+2400)/3.0-0.5
inside=(gi>=0)&(gi<=dem.shape[1]-1)&(gj>=0)&(gj<=dem.shape[0]-1)
z=ndi.map_coordinates(dem,[np.clip(gj,0,dem.shape[0]-1),np.clip(gi,0,dem.shape[1]-1)],order=3,mode='nearest')
# outside data: blend to edge value (nearest already) and soften
dist=ndi.distance_transform_edt(~inside)
zs=ndi.gaussian_filter(z,6);w=np.clip(dist/40,0,1);z=z*(1-w)+zs*w
z=ndi.gaussian_filter(z,0.6)
# carve: lower terrain under the lofted oval surface so the mesh sits above it (mesh = collision/visual truth there)
from PIL import ImageDraw
M=np.load('../build/oval_mesh_data.npz');V=M['V']
def px(p):return [((p[0]+N/2*res)/res,(N/2*res-p[1])/res)]
img=Image.new('L',(N,N),0);dr=ImageDraw.Draw(img)
outer=[((v[0]/res+N/2),(N/2-v[1]/res)) for v in V[:,0]];inner=[((v[0]/res+N/2),(N/2-v[1]/res)) for v in V[:,-1]]
dr.polygon(outer,fill=255);dr.polygon(inner,fill=0)
foot=np.array(img)[::-1]>0                       # flip so row 0 = south like z
foot=ndi.binary_dilation(foot,iterations=2)
w_=ndi.gaussian_filter(foot.astype(float),2.0)
z=z-1.0*w_
np.save('../build/terrain_z_m.npy',z)
Image.fromarray((foot[::-1]*255).astype(np.uint8)).save('../build/mask_track_carve.png')
zmin,zmax=float(np.floor(z.min())-1),float(np.ceil(z.max())+1)
h16=np.clip((z-zmin)/(zmax-zmin)*65535,0,65535).astype(np.uint16)
Image.fromarray(h16[::-1]).save('../build/rockingham_heightmap_16bit.png')   # image row 0 = north
meta=dict(size_px=N,metres_per_px=res,z_min_m=zmin,z_max_m=zmax,height_range_m=zmax-zmin,origin_ftUS=[1817120.0,446211.0],crs='NAD83(2011)/NC ftUS (EPSG:6543) + NAVD88',
          data_valid_halfwidth_m=2400*FT,note='image row 0 = north; set BeamNG import maxHeight = height_range_m, terrain base z = z_min_m')
json.dump(meta,open('../build/terrain_meta.json','w'),indent=1)
# material masks (asphalt from LiDAR intensity)
am=np.load('asphalt_mask_wide.npy')
a=ndi.map_coordinates(am.astype(float),[np.clip(gj,0,am.shape[0]-1),np.clip(gi,0,am.shape[1]-1)],order=1)>0.5
a&=inside
Image.fromarray((a[::-1]*255).astype(np.uint8)).save('../build/mask_asphalt.png')
print('terrain z',z.min(),z.max(),'range',zmax-zmin,'asphalt px',a.sum(),'valid inside frac',inside.mean())
