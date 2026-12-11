"""Phase B2: rasterise ALL ground returns of the 15 tiles to a 4096x4096 1 m grid (world metres, origin=local origin).
Grid centre = world (-300, 0) m. Outputs ../build/ext_ground_z.npy (mean z m, nan where empty), ext_ground_n.npy, ext_intensity.npy. Run from data/."""
import laspy,glob,numpy as np,time
FT=0.3048006096;OX,OY=1817120.,446211.
N=4096;XC,YC=-300.,0.;X0=XC-N/2;Y0=YC-N/2
sz=np.zeros((N,N),np.float64);sn=np.zeros((N,N),np.int32);si=np.zeros((N,N),np.float64)
t0=time.time()
for f in sorted(glob.glob('las_extracted/*.las')):
    r=laspy.LasReader(open(f,'rb'));k=0
    for pts in r.chunk_iterator(3_000_000):
        c=np.asarray(pts.classification);m=c==2
        if not m.any():continue
        x=(np.asarray(pts.x)[m]-OX)*FT;y=(np.asarray(pts.y)[m]-OY)*FT;z=np.asarray(pts.z)[m]*FT;I=np.asarray(pts.intensity)[m].astype(float)
        ix=((x-X0)).astype(int);iy=((y-Y0)).astype(int);ok=(ix>=0)&(ix<N)&(iy>=0)&(iy<N)
        ix,iy,z,I=ix[ok],iy[ok],z[ok],I[ok]
        np.add.at(sz,(iy,ix),z);np.add.at(sn,(iy,ix),1);np.add.at(si,(iy,ix),I);k+=len(ix)
    print(f,k,'%.0fs'%(time.time()-t0),flush=True)
zz=np.where(sn>0,sz/np.maximum(sn,1),np.nan);ii=np.where(sn>0,si/np.maximum(sn,1),np.nan)
np.save('../build/ext_ground_z.npy',zz.astype('f4'));np.save('../build/ext_ground_n.npy',sn.astype('u2'));np.save('../build/ext_intensity.npy',ii.astype('f4'))
print('coverage %.1f%% of grid'%(100*(sn>0).mean()),'z',np.nanmin(zz),np.nanmax(zz))
