"""Phase B3: extended 4096x4096 terrain (1 m/px), centre world (-300,0) m. Run from data/. Uses build/ext_*.npy from phase_b2_extend.py."""
import numpy as np,json
from scipy import ndimage as ndi
from PIL import Image,ImageDraw
N=4096;XC,YC=-300.,0.;X0=XC-N/2;Y0=YC-N/2
z=np.load('../build/ext_ground_z.npy').astype('f8');inten=np.load('../build/ext_intensity.npy').astype('f8');cnt=np.load('../build/ext_ground_n.npy')
cov=~np.isnan(z)
# coverage envelope = closed hull of data: fill holes up to ~60 m
env=ndi.binary_closing(cov,structure=np.ones((3,3)),iterations=25)
env=ndi.binary_fill_holes(env)
idx=ndi.distance_transform_edt(~cov,return_distances=False,return_indices=True)
zf=z[tuple(idx)]                                           # nearest valid
d_env=ndi.distance_transform_edt(env)                     # inside distance to outside
dout=ndi.distance_transform_edt(~env)                     # outside distance to data
hole=env&~cov
zs=ndi.gaussian_filter(zf,1.0)
zfill=np.where(hole,ndi.gaussian_filter(zf,3.0),zf)
# outside envelope: blend nearest-edge height toward a heavily smoothed surface (no fake relief)
far=ndi.gaussian_filter(zf,150,mode="nearest")
w=np.clip(dout/60,0,1)
zout=zfill*(1-w)+far*w
zt=np.where(env,zfill,zout)
zt=ndi.gaussian_filter(zt,0.7)
# carve under oval mesh
M=np.load('../build/oval_mesh_data.npz');V=M['V']
img=Image.new('L',(N,N),0);dr=ImageDraw.Draw(img)
tp=lambda p:[(v[0]-X0,v[1]-Y0) for v in p]
dr.polygon(tp(V[:,0]),fill=255);dr.polygon(tp(V[:,-1]),fill=0)
foot=ndi.binary_dilation(np.array(img)>0,iterations=2)
zt0=zt.copy();np.save('../build/terrain4096_z_orig.npy',zt0.astype('f4'))
zt=zt-1.0*ndi.gaussian_filter(foot.astype(float),2.0)
import importlib.util as _u;_sp=_u.spec_from_file_location('infra_plan','../scripts/infra_plan.py');IP=_u.module_from_spec(_sp);_sp.loader.exec_module(IP)
RIB,TUN=IP.plan(zt0,V)
import json as _j
_L='../build/levels/rockingham/';_rd=_j.load(open(_L+'roads.json'));_mt=_j.load(open(_L+'roads_meta.json'))
for _R in RIB:                      # keep the AI/nav DecalRoads for the pit connectors in step with the planned geometry
    if _R['name'] in ('pit_entrance','pit_exit'):
        for _i,_m in enumerate(_mt):
            if _m['name']==_R['name']:_rd[_i]=[[round(float(x),3),round(float(y),3),round(float(z),3),round(float(w),2)] for x,y,z,w in zip(_R['xy'][:,0],_R['xy'][:,1],_R['z'],_R['w'])];_m['length_m']=round(float(IP._arc(_R['xy'])[-1]),1);_m['nodes']=len(_rd[_i])
_j.dump(_rd,open(_L+'roads.json','w'));_j.dump(_mt,open(_L+'roads_meta.json','w'),indent=1)
np.savez('../build/pit_connectors.npz',**{R['name']+'_xy':R['xy'] for R in RIB if R['name'] in ('pit_entrance','pit_exit')},**{R['name']+'_w':R['w'] for R in RIB if R['name'] in ('pit_entrance','pit_exit')});zt=IP.carve_ribbons(zt,RIB);print('ribbons',len(RIB));zt=IP.carve_tunnels(zt,TUN)
np.save('../build/terrain4096_z.npy',zt.astype('f4'))
zmin,zmax=float(np.floor(zt.min())-1),float(np.ceil(zt.max())+1)
h=np.clip((zt-zmin)/(zmax-zmin)*65535,0,65535).astype(np.uint16)
L='../build/levels/rockingham/'
Image.fromarray(h[::-1]).save(L+'rockingham_heightmap_4096_16bit.png')
asph=(ndi.gaussian_filter(np.nan_to_num(inten,nan=60000),1.0)<46500)&cov
Image.fromarray((asph[::-1]*255).astype(np.uint8)).save(L+'mask_asphalt_4096.png')
Image.fromarray((foot[::-1]*255).astype(np.uint8)).save(L+'mask_track_carve_4096.png')
Image.fromarray((env[::-1]*255).astype(np.uint8)).save(L+'mask_data_coverage_4096.png')
meta=dict(size_px=N,metres_per_px=1.0,centre_world_m=[XC,YC],x_range_m=[X0,X0+N],y_range_m=[Y0,Y0+N],z_min_m=zmin,z_max_m=zmax,height_range_m=zmax-zmin,
 data_coverage_pct=float(100*env.mean()),note='image row 0 = north; outside coverage mask heights are smoothed extrapolation (no real relief)')
json.dump(meta,open(L+'terrain_meta_4096.json','w'),indent=1)
print(meta)
