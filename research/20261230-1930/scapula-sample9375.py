"""Diagnostic actual scapula extra-depth field. Bone-local signed depth
and gradient on sampled barycentric points, no acceptance by sampling."""
from pathlib import Path
import numpy as np,json,hashlib,sys,pickle
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
R=Path('research');D=Path('../../work1930hi9375/prism-pose-0.9375');G=Path('../../work1930advance');O=Path('../../work1930bonefix');P=Path('/tmp/native-lat-field0200');S=.00555;s=S;H=lambda b:hashlib.sha256(b).hexdigest();AT=Path('/tmp/atlas0530');N=lambda x:np.linalg.norm(x,axis=-1)
r=json.load(open(D/'slide-decoded-bone1200.json'));bone=next(x for x in r['rows']if x['bone']=='scapula')['restRelative'];part=np.load(D/'compact-common-partition1200.npz');F=part['faces'].astype(int);source=np.load(D/'conforming-common-slide1200-diagnostic.npz')['source64'][part['used']];V=np.fromfile(D/'slide-decoded.bin','<f8').reshape(-1,3)/S;chart=pickle.load(open(G/'base-chart.pkl','rb'));base=np.load(G/'minslack-field-slide-0.9375-main.npz');shape=tuple(map(int,base['sourceShape']));g=np.load('../../work1300/results/low-grid-owner-slide1300.npz');locked=set(map(int,g['locked']))
bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'));I={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]};B=Bone('FMA13395.stl',I);rig=json.load(open('../../work1830/rig-refine-bones1830.json'))['0.9375']['scapula'];rot=Rotation.from_quat(rig['q']);p=np.asarray(rig['p'])/S;r0=np.asarray(rig['rest'])/S
def sd(pts):
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(pts));B.d.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(pts),deep=False),u);return vtk_to_numpy(u).copy()
def transform(v):return rot.inv().apply(v-p)+r0
bad=bone['violationIDs']+bone['unresolvedIDs'];vs=np.unique(F[bad]);nodes=set()
for i in vs:
 t,idx,w,den=chart[i];assert t==0;nodes.update(int(j)for j,q in zip(idx,w)if q)
assert not nodes&locked
# Include one lattice halo of free nodes as regularized support, so
# correction can spread smoothly. Only activate main grid nodes.
xyz=np.stack(np.unravel_index(np.arange(np.prod(shape)),shape),1)
idx=np.array(sorted(nodes));cc=xyz[idx];halo=((abs(xyz[:,None,:]-cc[None,:,:])<=1).all(2)).any(1);free=np.array(sorted(set(np.flatnonzero(halo))-locked));lookup={v:i for i,v in enumerate(free)}
# All source faces affected by these nodes, not just failed faces.
active=np.zeros(len(V),bool);stencil=np.zeros((len(V),4));nodeids=np.full((len(V),4),-1,dtype=int)
for i,r in enumerate(chart):
 if r and r[0]==0:
  _,ids,w,d=r;z=[lookup.get(int(j),-1)for j in ids];nodeids[i]=z;stencil[i]=[float(v/d)for v in w];active[i]=any(k>=0 and w[j]>0 for j,k in enumerate(z))
# Region of bone support no adjacent muscle contact is assumed; later all
# stock muscles independently rechecked. Include every affected face
# whose local AABB can touch scapula, then sample 4x4 barycentric grid.
fids=np.flatnonzero(active[F].any(1));u=transform(V[F[fids]].reshape(-1,3)).reshape(-1,3,3);possible=((u.min(1)<=B.hi+.1)&(B.lo-.1<=u.max(1))).all(1);fids=fids[possible]
# Dense samples on failing faces; coarser rest of support.
bary=np.array([[i/4,j/4,1-(i+j)/4]for i in range(5)for j in range(5-i)])
T=source[F[fids]];U=V[F[fids]];tv=np.einsum('pj,fjk->fpk',bary,T).reshape(-1,3);uv=np.einsum('pj,fjk->fpk',bary,U).reshape(-1,3);local=transform(uv);ds=sd(tv);du=sd(local);extra=np.maximum(-du,0)-np.maximum(-ds,0)
# Target below previous 0.1 mm by margin; preserve existing lower-depth points.
sel=np.flatnonzero(extra>.075);print('faces',len(fids),'free',len(free),'samples',len(extra),'near',len(sel),'max',extra.max(),flush=True)
print('near point extra range',extra[sel].min(),extra[sel].max(),flush=True)
grad=[];eps=.0001
for k in range(3):
 vv=np.zeros(3);vv[k]=eps;grad.append((sd(local[sel]+vv)-sd(local[sel]-vv))/(2*eps))
grad=np.stack(grad,1);direction=rot.apply(grad);print('grad range',direction.min(0),direction.max(0),'mean',direction.mean(0),flush=True)
np.savez_compressed(O/'scape-samples9375.npz',free=free,nodeids=nodeids,stencil=stencil,faces=F,fids=fids,bary=bary,sel=sel,extra=extra[sel],gradient=direction,source=source,active=active)
