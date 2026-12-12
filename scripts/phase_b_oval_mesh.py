"""Phase B2: loft the banked oval surface from measured midline profiles -> COLLADA (.dae). Run from data/."""
import numpy as np, json
from scipy.ndimage import gaussian_filter, gaussian_filter1d, median_filter
FT=0.3048006096
P=np.load('oval_midline_profiles.npz');st,d,prof,X,Y,nx,ny=[P[k] for k in ('st','d','prof','X','Y','nx','ny')]
S=len(st);D=len(d)
# smooth measured surface lightly along and across
pz=gaussian_filter(prof,(8.0,1.5),mode=('wrap','nearest'))
# per-station crest (outer edge) and toe (inner edge) from the profile
slope=np.degrees(np.arctan(-np.gradient(pz,1.0,axis=1)))        # + = falls inward
jc=np.zeros(S,int);jt=np.zeros(S,int)
dm=np.arange(D)
for i in range(S):
    lo,hi=np.searchsorted(d,-46),np.searchsorted(d,-14)
    jc[i]=lo+np.argmax(pz[i,lo:hi])                                # crest = highest point outboard of centre
    j=np.searchsorted(d,8)
    while j<np.searchsorted(d,34) and slope[i,j]>3.0:j+=1                            # walk inward until flat apron
    jt[i]=j
# --- edges: outer = measured outer wall line (smoothed circularly); inner = end of the paved apron measured from the orthophoto
from scipy.ndimage import map_coordinates
def circ_fill(w,maxgap=400):
    ok=np.isfinite(w);g=np.nonzero(ok)[0];ext=np.r_[g-S,g,g+S];vals=np.r_[w[g],w[g],w[g]];return np.interp(np.arange(S),ext,vals)
def circ_smooth(w,med,sig):
    return gaussian_filter1d(median_filter(w,med,mode='wrap'),sig,mode='wrap')
WR=np.load('wall_rings.npz');d_out=circ_smooth(circ_fill(WR['outer_d']),121,90)
mos=np.load('ortho/mosaic_2ft.npy',mmap_mode='r');ds=np.arange(10,130,1.0);d_ap=np.zeros(S)
chan=[np.asarray(mos[...,k]).astype('f4') for k in range(3)]
for i in range(S):
    x=X[i]+ds*nx[i];y=Y[i]+ds*ny[i];r=(3800-y)/2;c=(x+7200)/2
    rgb=np.stack([map_coordinates(ch,[r,c],order=1) for ch in chan],-1)/255.;V=rgb.max(1);Sa=(V-rgb.min(1))/np.maximum(V,1e-3)
    grey=(Sa<0.09)&(V>0.35)&(np.abs(rgb[:,0]-rgb[:,2])<0.05)
    gl=np.convolve(grey.astype(float),np.ones(5)/5,'same')>0.5      # tolerate lane paint / small gaps
    j=0
    while j<len(ds)-1 and gl[j]:j+=1
    d_ap[i]=ds[j]
# the old version clipped the measured apron end to 48 ft, which made the apron far too narrow. Stations where the grey run never ends (infield pavement continues
# straight on) or ends at the very start are unreliable: they are filled from their neighbours. The LiDAR profile only reaches +-70 ft, so that is the ceiling.
d_ap=np.where((d_ap>=100)|(d_ap<=30),np.nan,d_ap);d_ap=circ_fill(d_ap)
d_in=gaussian_filter1d(np.clip(circ_smooth(d_ap,201,110),50,69),60,mode='wrap')
# --- low-pass the two edges as closed XY curves with a pass-band for the low harmonics (keeps the D shape / size, removes bumps)
def fsm(P,k0=4.0,w=9.0):
    F=np.fft.rfft(P,axis=0);k=np.arange(F.shape[0]).astype(float);H=np.exp(-(np.maximum(k-k0,0)/w)**2);return np.fft.irfft(F*H[:,None],n=len(P),axis=0)
M0=np.c_[X,Y];NN=np.c_[nx,ny]
E_out=fsm(M0+NN*d_out[:,None]);E_in=fsm(M0+NN*d_in[:,None])
d_out=((E_out-M0)*NN).sum(1);d_in=((E_in-M0)*NN).sum(1)
# toe of the banking (where the apron starts): used for the white apron line
d_toe=gaussian_filter1d(median_filter(d[jt].astype(float),121,mode='wrap'),90,mode='wrap')
d_toe=np.clip(d_toe,d_out+4,d_in-3)
print('apron end d_in ft: min %.0f median %.0f max %.0f -> width beyond toe %.1f m median'%(d_in.min(),np.median(d_in),d_in.max(),np.median(d_in-d_toe)*0.3048))
print('outer wall d %.1f..%.1f  apron end d %.1f..%.1f  toe %.1f..%.1f'%(d_out.min(),d_out.max(),d_in.min(),d_in.max(),d_toe.min(),d_toe.max()))
np.savez('edge_curves.npz',d_out=d_out,d_in=d_in,d_toe=d_toe)
NC=44;u=np.linspace(0,1,NC)
V=np.zeros((S,NC,3));
for i in range(S):
    dd=d_out[i]+u*(d_in[i]-d_out[i])
    zz=np.interp(dd,d,pz[i])
    V[i,:,0]=E_out[i,0]+u*(E_in[i,0]-E_out[i,0]);V[i,:,1]=E_out[i,1]+u*(E_in[i,1]-E_out[i,1]);V[i,:,2]=zz
V=V*FT                                                          # metres
z_lift=0.02
V[:,:,2]+=z_lift
# stationing in metres along midline for UV
seg=np.hypot(np.diff(np.r_[X,X[0]]),np.diff(np.r_[Y,Y[0]]))*FT;sm=np.r_[0,np.cumsum(seg)];total=sm[-1]
widths=np.hypot(*(V[:,-1,:2]-V[:,0,:2]).T)
# closed loop quad grid -> triangles (winding so normals face up)
idx=lambda i,j:(i%S)*NC+j
tris=[]
for i in range(S):
    for j in range(NC-1):
        a,b,c,e=idx(i,j),idx(i,j+1),idx(i+1,j+1),idx(i+1,j)
        tris+= [(a,e,c),(a,c,b)]
base=S*NC;sk=V[:,-1,:].copy();sk[:,2]-=0.6
for i in range(S):
    a,b_=idx(i,NC-1),idx(i+1,NC-1);c,e=base+(i+1)%S,base+i
    tris+=[(a,b_,c),(a,c,e)]
tris=np.array(tris);verts=np.vstack([V.reshape(-1,3),sk])
# normals
fn=np.cross(verts[tris[:,1]]-verts[tris[:,0]],verts[tris[:,2]]-verts[tris[:,0]])
if fn[:,2].mean()<0: tris=tris[:,[0,2,1]];fn=-fn
vn=np.zeros_like(verts);np.add.at(vn,tris[:,0],fn);np.add.at(vn,tris[:,1],fn);np.add.at(vn,tris[:,2],fn)
vn/=np.linalg.norm(vn,axis=1,keepdims=True)
uv=np.zeros((S*NC+S,2))
for i in range(S):
    uv[i*NC:(i+1)*NC,0]=u*widths[i]/3.0     # 3 m texture tile across
    uv[i*NC:(i+1)*NC,1]=sm[i]/3.0
uv[S*NC:,0]=1;uv[S*NC:,1]=sm[:S]/3.0
# seam: duplicate-free closed loop; UV v wraps (tile count integer-ish not required)
def dae(name,verts,vn,uv,tris,mat,extra_nodes=''):
    f=lambda a:' '.join(f'{v:.4f}' for v in a.ravel())
    n=len(verts)
    return f'''<?xml version="1.0" encoding="utf-8"?>
<COLLADA xmlns="http://www.collada.org/2005/11/COLLADASchema" version="1.4.1">
<asset><contributor><authoring_tool>rockingham-beamng scripts/phase_b_oval_mesh.py</authoring_tool></contributor><unit name="meter" meter="1"/><up_axis>Z_UP</up_axis></asset>
<library_materials><material id="{mat}-mat" name="{mat}"><instance_effect url="#{mat}-fx"/></material></library_materials>
<library_effects><effect id="{mat}-fx"><profile_COMMON><technique sid="common"><phong><diffuse><color>0.18 0.18 0.19 1</color></diffuse></phong></technique></profile_COMMON></effect></library_effects>
<library_geometries>
<geometry id="{name}-mesh" name="{name}"><mesh>
<source id="{name}-pos"><float_array id="{name}-pos-a" count="{n*3}">{f(verts)}</float_array><technique_common><accessor source="#{name}-pos-a" count="{n}" stride="3"><param name="X" type="float"/><param name="Y" type="float"/><param name="Z" type="float"/></accessor></technique_common></source>
<source id="{name}-nrm"><float_array id="{name}-nrm-a" count="{n*3}">{f(vn)}</float_array><technique_common><accessor source="#{name}-nrm-a" count="{n}" stride="3"><param name="X" type="float"/><param name="Y" type="float"/><param name="Z" type="float"/></accessor></technique_common></source>
<source id="{name}-uv"><float_array id="{name}-uv-a" count="{n*2}">{f(uv)}</float_array><technique_common><accessor source="#{name}-uv-a" count="{n}" stride="2"><param name="S" type="float"/><param name="T" type="float"/></accessor></technique_common></source>
<vertices id="{name}-vtx"><input semantic="POSITION" source="#{name}-pos"/></vertices>
<triangles material="{mat}" count="{len(tris)}"><input semantic="VERTEX" source="#{name}-vtx" offset="0"/><input semantic="NORMAL" source="#{name}-nrm" offset="0"/><input semantic="TEXCOORD" source="#{name}-uv" offset="0" set="0"/><p>{' '.join(map(str,tris.ravel()))}</p></triangles>
</mesh></geometry></library_geometries>
<library_visual_scenes><visual_scene id="Scene"><node id="{name}" name="{name}" type="NODE"><instance_geometry url="#{name}-mesh"><bind_material><technique_common><instance_material symbol="{mat}" target="#{mat}-mat"><bind_vertex_input semantic="UVMap" input_semantic="TEXCOORD" input_set="0"/></instance_material></technique_common></bind_material></instance_geometry></node></visual_scene></library_visual_scenes>
<scene><instance_visual_scene url="#Scene"/></scene></COLLADA>'''
import os
os.makedirs('../build/art/shapes',exist_ok=True)
open('../build/art_src/rockingham_oval_surface.dae','w').write(dae('rockingham_oval_surface',verts,vn,uv,tris,'rockingham_asphalt'))
# collision copy (BeamNG convention: node named Colmesh-1); decimate along track by 2
keep=np.arange(0,S,2);ci=lambda i,j:(keep[i%len(keep)])*NC+j
ct=[]
for i in range(len(keep)):
    for j in range(NC-1):
        a,b,c,e=ci(i,j),ci(i,j+1),ci(i+1,j+1),ci(i+1,j);ct+=[(a,e,c),(a,c,b)]
ct=np.array(ct)
if np.cross(verts[ct[0,1]]-verts[ct[0,0]],verts[ct[0,2]]-verts[ct[0,0]])[2]<0: ct=ct[:,[0,2,1]]
open('../build/art_src/rockingham_oval_collision.dae','w').write(dae('Colmesh-1',verts,vn,uv,ct,'rockingham_asphalt'))
np.savez('../build/oval_mesh_data.npz',V=V,d_out=d_out,d_in=d_in,d_toe=d_toe,st=st)
# stats
z=V[:,:,2];print('stations',S,'cols',NC,'tris',len(tris),'collision tris',len(ct),'length m %.1f (%.3f mi)'%(total,total/1609.344))
print('z m range %.2f..%.2f'%(z.min(),z.max()),'width m %.1f..%.1f'%(widths.min(),widths.max()))
cross=np.degrees(np.arctan2(z[:,0]-z[:,-1],widths));print('mean cross-slope deg of whole band: min %.1f max %.1f'%(cross.min(),cross.max()))
json.dump(dict(length_m=float(total),stations=S,columns=NC),open('../build/oval_mesh_meta.json','w'))
