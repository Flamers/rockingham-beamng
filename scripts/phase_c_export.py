"""Phase C3: chain/clean road segments, add dragway + connectors, sample z, export importer-format roads.json + ai_paths.json. Run from data/."""
import numpy as np, json
from scipy.ndimage import map_coordinates, gaussian_filter1d
FT=0.3048006096;x0=-2400.;res=3.0
dem=np.load('dem_3ft_wide.npy')
def zft(x,y):
    return map_coordinates(dem,[(np.asarray(y)-x0)/res-0.5,(np.asarray(x)-x0)/res-0.5],order=1,mode='nearest')
# --- dragway ground profile west of window
D=np.load('dragway_west_points.npz');m=(D['c']==2)&(abs(D['y']-1788)<20)
xs_w=np.arange(-3700,-2399,25.);zw=[np.median(D['z'][m&(abs(D['x']-x)<12)]) if (m&(abs(D['x']-x)<12)).sum()>3 else np.nan for x in xs_w]
zw=np.array(zw);ok=~np.isnan(zw);zw=np.interp(xs_w,xs_w[ok],zw[ok])
def drag_z(x):
    x=np.asarray(x,float);out=zft(x,np.full_like(x,1788.))
    w=x<-2400;out=np.where(w,np.interp(x,xs_w,zw),out);return out
def chain(segs,gap=70):
    segs=[s for s in segs];out=[]
    used=[False]*len(segs)
    while not all(used):
        i=used.index(False);used[i]=True;cur=np.c_[segs[i]['x'],segs[i]['y']];w=[segs[i]['width_ft']]
        changed=True
        while changed:
            changed=False
            for j,s in enumerate(segs):
                if used[j]:continue
                p=np.c_[s['x'],s['y']]
                for a,b,rev_cur,rev_p in ((cur[-1],p[0],False,False),(cur[-1],p[-1],False,True),(cur[0],p[-1],True,False),(cur[0],p[0],True,True)):
                    if np.hypot(*(a-b))<gap:
                        c=cur[::-1] if rev_cur else cur;q=p[::-1] if rev_p else p
                        if rev_cur and False:pass
                        cur=np.vstack([c,q]) if not rev_cur else np.vstack([q[::-1] if False else q,c][::1]) if False else np.vstack([c,q])
                        w.append(s['width_ft']);used[j]=True;changed=True;break
                if changed:break
        out.append((cur,float(np.median(w))))
    return out
R=json.load(open('../build/roads_regions.json'))
roads=[];meta=[]
def add(name,pts,wft,region,conf,z=None):
    pts=np.asarray(pts);L=np.sum(np.hypot(*np.diff(pts,axis=0).T))
    n=max(int(L/25),3);t=np.r_[0,np.cumsum(np.hypot(*np.diff(pts,axis=0).T))];tt=np.linspace(0,t[-1],n)
    xs=np.interp(tt,t,pts[:,0]);ys=np.interp(tt,t,pts[:,1])
    xs=gaussian_filter1d(xs,1.5,mode='nearest');ys=gaussian_filter1d(ys,1.5,mode='nearest');xs[0],ys[0]=pts[0];xs[-1],ys[-1]=pts[-1]
    zz=(z(xs) if z else zft(xs,ys))*FT
    nodes=[[round(float(a*FT),3),round(float(b*FT),3),round(float(c),3),round(float(max(wft,12)*FT),2)] for a,b,c in zip(xs,ys,zz)]
    roads.append(nodes);meta.append(dict(index=len(roads)-1,name=name,region=region,confidence=conf,length_m=round(float(L*FT),1),width_m=round(float(max(wft,12)*FT),1),nodes=len(nodes)))
for region,conf in (('infield_course','auto-traced, verified overlay'),('south_short_tracks','auto-traced, verified overlay'),('pit_garage','low: pit road location inferred'),('south_apron','low: apron links, partial')):
    segs=[r for r in R if r['region']==region]
    for k,(pts,w) in enumerate(chain(segs)):
        if np.sum(np.hypot(*np.diff(pts,axis=0).T))<120:continue
        add(f'{region}_{k:02d}',pts,w,region,conf)
# dragway lanes (measured): centres y=1773 and 1803, x from -650 (staging) to -3700 (strip continues)
for nm,y in (('dragway_lane_A',1773.),('dragway_lane_B',1803.)):
    add(nm,[[-650.,y],[-3700.,y]],18.,'dragway','measured lane centres from LiDAR intensity; strip extent west of -3700 not captured',z=drag_z)
json.dump(roads,open('../build/levels/rockingham/roads.json','w'))
json.dump(meta,open('../build/levels/rockingham/roads_meta.json','w'),indent=1)
# AI path for the oval: racing line = midline, offset -6 ft (low line) ; counter-clockwise
P=np.load('oval_midline_profiles.npz');X=P['X'];Y=P['Y'];nx=P['nx'];ny=P['ny']
off=-6.0;ox=X+off*nx;oy=Y+off*ny;zo=zft(ox,oy)*FT
# use mesh height instead of dem for the oval
M=np.load('../build/oval_mesh_data.npz');V=M['V']
zline=np.array([np.interp(off,[0],[0]) for _ in range(1)])  # placeholder to keep numpy import used
mid=V.shape[1]//2;zo=V[:,mid,2]
ai=[dict(name='oval_racing_line_ccw',closed=True,nodes=[[round(float(a*FT),2),round(float(b*FT),2),round(float(c),2),round(15*FT,1)] for a,b,c in zip(ox[::6],oy[::6],zo[::6])])]
json.dump(ai,open('../build/levels/rockingham/ai_paths.json','w'))
print(len(roads),'roads;',sum(m['length_m'] for m in meta),'m total;  oval AI nodes',len(ai[0]['nodes']))
for m in meta:print(m['index'],m['name'],m['length_m'],'m',m['width_m'],'m wide',m['confidence'][:30])
import matplotlib;matplotlib.use('Agg');import matplotlib.pyplot as plt
fig,ax=plt.subplots(figsize=(22,16))
for r in roads:
    a=np.array(r);ax.plot(a[:,0]/FT,a[:,1]/FT,'-',lw=1.5)
ax.plot(ox,oy,'k-',lw=.8);ax.set_aspect('equal');ax.grid(alpha=.3);plt.tight_layout();plt.savefig('../build/roads_export.png',dpi=40)
