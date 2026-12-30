"""Scapular-plane posterior/exterior analysis to construct a coherent
contact-aware target (not accepted candidate). Avoid independent vertex
normal pushes that create wrinkles. Source and rigid posed scapula mesh
verified. Heightfield is strictly diagnostic, exact all-bone/triangle
test still required."""
from pathlib import Path
import numpy as np,json,hashlib,ctypes as C,re,sys
from scipy.spatial.transform import Rotation
from scipy.ndimage import map_coordinates,maximum_filter,gaussian_filter
from PIL import Image
exec(Path('../../work1000/results/sliding-variant1000.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work1030/results');orig0=orig
# Source plane basis and rasterization from previous exact source diagnostic.
import ctypes as C
src=Path('../../work1000/results/scapular-overlap-sliding1000.py').read_text()
exec(src[src.index('# Actual source scapula triangle mesh.'):src.index('data=[(')])
# Restore combined-pair variables shadowed by projection script.
orig=orig0;nlat=len(L);q=np.load(OUT/'sliding-combined-first1000.npz');z=orig.copy();z[q['index']]=q['position'];vv=z.astype(float)/S
baseLocal=local(cur,87);newLocal=local(vv,87);step=.5;db=rast(vbone,Fbone,step);dv=rast(vbone*np.array([1,1,-1]),Fbone,step);front=db;back=-dv;mask=np.isfinite(front)&np.isfinite(back)
# Use bilinear interpolation only over interiors; near rim undefined and
# handled by independent mesh tests, not extrapolated attachment.
def surf(v):
 qr=((v[:,:2]-lo)/step-.5).T[[1,0]]
 a=map_coordinates(np.where(mask,front,0),qr,order=1,mode='constant',cval=0);b=map_coordinates(np.where(mask,back,0),qr,order=1,mode='constant',cval=0);m=map_coordinates(mask.astype(float),qr,order=1,mode='constant',cval=0)>.999999
 return a,b,m,qr
a0,b0,m0,c0=surf(baseLocal);a,b,m,c=surf(newLocal)
# Actual signed distance data for simply classifying penetrating points.
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
import vtk
AT=Path('/tmp/atlas0530');s=S;bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'));r0=json.load(open('../results/rig-stock86-87.json'))['87']['scapula'];bone=Bone('FMA13395.stl',r0)
def sd(v):
 q=bone.back(v);u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(q));bone.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(q),deep=False),u);return vtk_to_numpy(u).copy()
I=np.flatnonzero(np.isin(labs,[7,8])&~fix);baseD=sd(cur[I]);newD=sd(vv[I]);violate=np.maximum(-newD,0)-np.maximum(-baseD,0)>.1;bad=I[violate];inside=I[newD<-.1]
print('bad',len(bad),'in projection',int(m[bad].sum()), 'prior projected',int(m0[bad].sum()),'prior posterior',int((m0[bad]&(baseLocal[bad,2]>=a0[bad]-.1)).sum()),'prior anterior',int((m0[bad]&(baseLocal[bad,2]<=b0[bad]+.1)).sum()),flush=True)
# Determine target posterior lift: among violating points inside projection,
# choose originally posterior if known; otherwise use local sheet broad
# side based on closest posterior/anterior side, separately count unknown.
side=np.where(m0&(baseLocal[:,2]<b0-.15),-1,1)
# Only correct curves that have a clear source-posterior geometric relation
# or no prior projection where candidate is closer to posterior surface.
unknown=~m0;side[unknown&(abs(newLocal[:,2]-b)<abs(a-newLocal[:,2]))]=-1
positive=bad[m[bad]&(side[bad]>0)];negative=bad[m[bad]&(side[bad]<0)]
print('positive',len(positive),'negative',len(negative),'max lift posterior',float((a[positive]-newLocal[positive,2]).max(initial=0)),'max lift anterior',float((newLocal[negative,2]-b[negative]).max(initial=0)),flush=True)
result={'scope':__doc__,'badVertices':len(bad),'projectionOK':int(m[bad].sum()),'priorProjection':int(m0[bad].sum()),'priorPosterior':int((m0[bad]&(baseLocal[bad,2]>=a0[bad]-.1)).sum()),'priorAnterior':int((m0[bad]&(baseLocal[bad,2]<=b0[bad]+.1)).sum()),'posterior':len(positive),'anterior':len(negative),'outOfProjection':int((~m[bad]).sum()),'releaseReady':False}
(OUT/'sliding-posterior-lift1030.json').write_text(json.dumps(result,indent=2))
# First smooth field trial: sample minimum lift at violated vertices;
# use max filter then Gaussian smoothing to create broad support. Positive
# and negative separated by anatomical side, not arbitrary vertex normal.
for radius in [3.,6.,10.]:
 LFT=np.zeros(mask.shape);RGT=np.zeros(mask.shape)
 for ids,arr,req in [(positive,LFT,a[positive]-newLocal[positive,2]+.5),(negative,RGT,newLocal[negative,2]-b[negative]+.5)]:
  at=np.rint(c[:,ids]).astype(int);ok=(at[0]>=0)&(at[0]<mask.shape[0])&(at[1]>=0)&(at[1]<mask.shape[1]);np.maximum.at(arr,(at[0,ok],at[1,ok]),np.maximum(req[ok],0))
  k=int(np.ceil(radius/step));arr[:]=gaussian_filter(maximum_filter(arr,size=2*k+1),sigma=max(1,k/3))
 d1=map_coordinates(LFT,c,order=1,mode='constant',cval=0);d2=map_coordinates(RGT,c,order=1,mode='constant',cval=0)
 d=np.where(side>0,d1,-d2);d[~np.isin(labs,[7,8])|fix]=0
 # smooth attenuation in world normal direction outside the scapula
 # surface. Avoid translating a whole distant sheet for one near vertex.
 sep=np.where(side>0,newLocal[:,2]-a,b-newLocal[:,2]);w=np.clip(1-np.maximum(sep,0)/(radius+2),0,1);w=w*w*(3-2*w);w[~m]=0;d*=w
 loc=newLocal.copy();loc[:,2]+=d;world=Rotation.from_quat(r0['q']).apply(loc@frame.T+pts['TS']-np.asarray(r0['rest'])/S)+np.asarray(r0['p'])/S;world[fix]=cur[fix]
 rawv=(world*S).astype('<f4');rawv[~np.isin(labs,[7,8])]=raw[~np.isin(labs,[7,8])];rawv[fix]=raw[fix]
 j=np.flatnonzero(np.any(rawv!=orig,1));p=OUT/f'sliding-lift-{radius:g}1030.npz';np.savez_compressed(p,index=j.astype('<u4'),position=rawv[j],latCount=nlat)
 ds=sd(rawv[I].astype(float)/S);dplus=np.maximum(-ds,0)-np.maximum(-baseD,0);row={'radiusMm':radius,'sha':H(p.read_bytes()),'modified':int((abs(d)>1e-6).sum()),'maxLiftMm':float(abs(d).max()),'verticesDeeper':int((dplus>.1).sum()),'maxDeeper':float(dplus.max())};result.setdefault('trials',[]).append(row);print(row,flush=True)
(OUT/'sliding-posterior-lift1030.json').write_text(json.dumps(result,indent=2))
