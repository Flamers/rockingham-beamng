"""Phase C4: imagery-guided pit road + connectors + extended dragway; z from the 4096 ground grid. Run from data/."""
import numpy as np, json
from scipy.ndimage import gaussian_filter1d, map_coordinates
FT=0.3048006096;N=4096;X0=-300-N/2;Y0=0-N/2
Z=np.load('../build/ext_ground_z.npy').astype('f8')
from scipy import ndimage as ndi
idx=ndi.distance_transform_edt(np.isnan(Z),return_distances=False,return_indices=True);Zf=ndi.gaussian_filter(Z[tuple(idx)],1.0)
def zw(xm,ym):return map_coordinates(Zf,[np.asarray(ym)-Y0-.5,np.asarray(xm)-X0-.5],order=1,mode='nearest')
L='../build/levels/rockingham/'
roads=json.load(open(L+'roads.json'));meta=json.load(open(L+'roads_meta.json'))
keep=[i for i,m in enumerate(meta) if m['region'] in('infield_course','south_short_tracks')]
roads=[roads[i] for i in keep];meta=[dict(meta[i]) for i in keep]
def add(name,pts_ft,wft,region,conf):
    p=np.asarray(pts_ft,float);t=np.r_[0,np.cumsum(np.hypot(*np.diff(p,axis=0).T))];n=max(int(t[-1]/25),3);tt=np.linspace(0,t[-1],n)
    x=np.interp(tt,t,p[:,0]);y=np.interp(tt,t,p[:,1])
    if n>6:
        x=gaussian_filter1d(x,1.5,mode='nearest');y=gaussian_filter1d(y,1.5,mode='nearest');x[0],y[0]=p[0];x[-1],y[-1]=p[-1]
    xm,ym=x*FT,y*FT;zm=zw(xm,ym)
    roads.append([[round(float(a),3),round(float(b),3),round(float(c),3),round(wft*FT,2)] for a,b,c in zip(xm,ym,zm)])
    meta.append(dict(index=len(roads)-1,name=name,region=region,confidence=conf,length_m=round(float(t[-1]*FT),1),width_m=round(wft*FT,1),nodes=n))
# pit road (imagery-traced): lane centre 10 ft below outer pit wall line
pit=lambda x:287+0.108*(x+670)
xs=np.linspace(-690,330,30)
add('pit_road',np.c_[xs,pit(xs)],30,'pit','imagery-traced from 0.5 ft orthophoto, medium')
add('pit_entrance',[[-690,pit(-690)],[-740,267],[-790,248],[-840,222]],26,'pit','imagery-traced, medium-low')
add('pit_exit',[[330,pit(330)],[390,410],[455,425],[520,435]],26,'pit','imagery-traced, medium-low')
# dragway: both lanes, staging x=-650 to end of strip x~-5950
for nm,y in (('dragway_lane_A',1773.),('dragway_lane_B',1803.)):
    add(nm,[[-650,y],[-5950,y]],18,'dragway','lane centres measured (y) from LiDAR; end of strip from orthophoto (approx)')
# connectors from automatic skeleton (long consistent segments), medium-low
raw=json.load(open('../build/roads_raw.json'))
for k,nm in ((101,'se_connector'),(143,'east_service_road'),(208,'dragway_access_road'),(269,'north_service_road'),(330,'dragway_service_N1'),(342,'dragway_service_N2')):
    p=raw[k];pts=np.c_[p['x'],p['y']][::4]
    add(nm,pts,p['width_ft'],'connector','auto-traced from LiDAR intensity, medium-low')
dl=np.c_[raw[297]['x']+raw[299]['x'],raw[297]['y']+raw[299]['y']][::4]
add('dragway_service_road',dl,30,'connector','auto-traced, medium-low')
json.dump(roads,open(L+'roads.json','w'));json.dump(meta,open(L+'roads_meta.json','w'),indent=1)
print(len(roads),'roads',round(sum(m['length_m'] for m in meta)),'m');
for m in meta[-14:]:print(m['index'],m['name'],m['length_m'],'m',m['confidence'][:35])
