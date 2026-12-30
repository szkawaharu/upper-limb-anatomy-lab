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

from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
# Cohesive side classification within near-bone projected slab.
for gap in [0.5,2.,5.,10.]:
 active=m&(newLocal[:,2]>=b-gap)&(newLocal[:,2]<=a+gap)&np.isin(labs,[7,8])
 idx=np.flatnonzero(active);mp=np.full(len(rest),-1,int);mp[idx]=np.arange(len(idx));E=np.unique(np.sort(Ffull[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);E=E[active[E].all(1)];i,j=mp[E].T;g=coo_matrix((np.ones(2*len(i)),(np.r_[i,j],np.r_[j,i])),shape=(len(idx),len(idx))).tocsr();ncomp,lab=connected_components(g,directed=False)
 rows=[]
 for cc in np.unique(lab[np.searchsorted(idx,bad[active[bad]])]):
  ids=idx[lab==cc];bid=np.intersect1d(ids,bad);rp=np.maximum(a[ids]-newLocal[ids,2]+.5,0);ra=np.maximum(newLocal[ids,2]-b[ids]+.5,0);row={'part':list(map(int,np.unique(labs[ids]))),'n':len(ids),'bad':len(bid),'priorPosterior':int((m0[ids]&(baseLocal[ids,2]>=a0[ids]-.1)).sum()),'priorAnterior':int((m0[ids]&(baseLocal[ids,2]<=b0[ids]+.1)).sum()),'maxPosteriorLift':float(rp.max()),'maxAnteriorLift':float(ra.max()),'sumPosterior2':float((rp**2).sum()),'sumAnterior2':float((ra**2).sum()),'mixedVertexSide':int((side[ids]>0).sum())};rows.append(row)
 print(gap,'components',len(rows),sorted(rows,key=lambda q:-q['bad'])[:12],flush=True);result.setdefault('connected',[]).append({'gap':gap,'rows':rows})
(OUT/'sliding-side-components1030.json').write_text(json.dumps(result,indent=2))
