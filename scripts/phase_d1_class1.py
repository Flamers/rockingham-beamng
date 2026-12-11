"""Phase D1: all class-1 (unclassified: walls, fences, poles, vehicles) returns in the facility area with height above ground. Run from data/."""
import laspy,glob,numpy as np
from scipy.ndimage import map_coordinates
FT=0.3048006096;OX,OY=1817120.,446211.;N=4096;X0=-300-N/2;Y0=-N/2
Z=np.load('../build/ext_ground_z.npy').astype('f8')
from scipy import ndimage as ndi
idx=ndi.distance_transform_edt(np.isnan(Z),return_distances=False,return_indices=True);Zf=ndi.gaussian_filter(Z[tuple(idx)],0.7)
X=[];Y=[];H=[];ZZ=[];C=[]
for f in sorted(glob.glob('las_extracted/*.las')):
    r=laspy.LasReader(open(f,'rb'))
    for pts in r.chunk_iterator(3_000_000):
        c=np.asarray(pts.classification);m=(c==1)|(c==6)|(c==5)
        if not m.any():continue
        x=(np.asarray(pts.x)[m]-OX);y=(np.asarray(pts.y)[m]-OY);z=np.asarray(pts.z)[m]
        k=(x>-6300)&(x<2600)&(y>-2600)&(y<2800)
        if not k.any():continue
        x,y,z,cc=x[k],y[k],z[k],c[m][k]
        g=map_coordinates(Zf,[y*FT-Y0-.5,x*FT-X0-.5],order=1,mode='nearest')/FT
        X.append(x.astype('f4'));Y.append(y.astype('f4'));H.append((z-g).astype('f4'));ZZ.append(z.astype('f4'));C.append(cc)
    print(f,sum(len(a) for a in X),flush=True)
np.savez('class1_all.npz',x=np.concatenate(X),y=np.concatenate(Y),hag=np.concatenate(H),z=np.concatenate(ZZ),c=np.concatenate(C))
