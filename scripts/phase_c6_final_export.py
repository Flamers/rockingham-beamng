"""Phase C8: final road export (all tiers). Run from data/."""
import numpy as np, json
from scipy.ndimage import gaussian_filter1d, map_coordinates
from scipy import ndimage as ndi
FT=0.3048006096;N=4096;X0=-300-N/2;Y0=-N/2
Z=np.load('../build/ext_ground_z.npy').astype('f8')
idx=ndi.distance_transform_edt(np.isnan(Z),return_distances=False,return_indices=True);Zf=ndi.gaussian_filter(Z[tuple(idx)],1.0)
zw=lambda xm,ym:map_coordinates(Zf,[np.asarray(ym)-Y0-.5,np.asarray(xm)-X0-.5],order=1,mode='nearest')
L='../build/levels/rockingham/'
roads=json.load(open(L+'roads.json'));meta=json.load(open(L+'roads_meta.json'))
keep=[i for i,m in enumerate(meta) if m['region'] in('infield_course','south_short_tracks')]
roads=[roads[i] for i in keep];meta=[dict(meta[i]) for i in keep]
for m in meta:m.setdefault('surface','asphalt');m.setdefault('drivable',True)
def add(name,pts_ft,wft,region,conf,surface='asphalt',drivable=True):
    p=np.asarray(pts_ft,float);t=np.r_[0,np.cumsum(np.hypot(*np.diff(p,axis=0).T))];n=max(int(t[-1]/25),3);tt=np.linspace(0,t[-1],n)
    x=np.interp(tt,t,p[:,0]);y=np.interp(tt,t,p[:,1])
    if n>6:x=gaussian_filter1d(x,1.5,mode='nearest');y=gaussian_filter1d(y,1.5,mode='nearest');x[0],y[0]=p[0];x[-1],y[-1]=p[-1]
    xm,ym=x*FT,y*FT;zm=zw(xm,ym)
    roads.append([[round(float(a),3),round(float(b),3),round(float(c),3),round(wft*FT,2)] for a,b,c in zip(xm,ym,zm)])
    meta.append(dict(index=len(roads)-1,name=name,region=region,confidence=conf,surface=surface,drivable=drivable,length_m=round(float(t[-1]*FT),1),width_m=round(wft*FT,1),nodes=n))
# dragway lanes: centre line fitted to the two concrete walls (LiDAR); lanes +-15 ft
for nm,off in (('dragway_lane_A',-15),('dragway_lane_B',15)):
    xs=np.linspace(-650,-5950,120);add(nm,[(x,1756.7+0.01117*(x+3900)+off) for x in xs],18,'dragway','fitted to wall lines (LiDAR) x>-3950, extrapolated west to -5950 (orthophoto agrees)')
# pit road: measured from 0.5 ft orthophoto (wall-to-wall 43.2 ft; asphalt lane 26.8 ft; concrete stall strip 16.4 ft)
ref=lambda x:297+0.108*(x+670)          # track-side wall line minus 12 ft ~ lane edge reference used for the measurement
n_=np.array([-0.1072,0.9942])           # unit normal toward the track
def off(x,t):return [x+t*n_[0],ref(x)+t*n_[1]]
xs=np.linspace(-690,330,30)
add('pit_road_lane',[off(x,-1.5) for x in xs],26.8,'pit','measured from orthophoto: lane 26.8 ft (sd ~1), see pit_width notes')
add('pit_stall_apron',[off(x,-23.2) for x in xs],16.4,'pit','measured from orthophoto: concrete strip 16.4 ft',surface='concrete',drivable=False)
add('pit_entrance',[off(-690,-1.5),[-740,276],[-790,257],[-840,231]],26,'pit','imagery-traced, medium-low')
add('pit_exit',[off(330,-1.5),[390,418],[455,433],[520,443]],26,'pit','imagery-traced, medium-low')
# public paved roads from LiDAR class 11
for k,p in enumerate(json.load(open('../build/roads_class11.json'))):
    pts=np.c_[p['x'],p['y']][::3]
    add(f'public_paved_{k:02d}',pts,max(p['width_ft'],24),'public_road','LiDAR class 11 (road surface) skeleton; dual carriageways appear as one wide road',drivable=True)
# imagery-traced roads
for r in json.load(open('../build/roads_snapped.json')):
    add(r['name'],np.c_[r['x'],r['y']][::2],r['width_ft'],'imagery_roads','waypoint-guided trace on 2 ft orthophoto, medium',surface=r['surface'])
json.dump(roads,open(L+'roads.json','w'));json.dump(meta,open(L+'roads_meta.json','w'),indent=1)
from collections import Counter
print(len(roads),'roads',round(sum(m['length_m'] for m in meta)/1000,1),'km');print(Counter(m['region'] for m in meta))
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
mos=np.load('ortho/mosaic_2ft.npy')[::4,::4]
fig,ax=plt.subplots(figsize=(26,15));ax.imshow(mos,extent=[-7200,5600,-3800,3800])
col={'public_road':'red','imagery_roads':'magenta','pit':'yellow','dragway':'cyan','infield_course':'lime','south_short_tracks':'lime'}
for r,m in zip(roads,meta):a=np.array(r);ax.plot(a[:,0]/FT,a[:,1]/FT,'-',color=col.get(m['region'],'white'),lw=1.4)
ax.set_xlim(-7200,5600);ax.set_ylim(-3800,3800);plt.tight_layout();plt.savefig('../build/roads_final.png',dpi=45)
