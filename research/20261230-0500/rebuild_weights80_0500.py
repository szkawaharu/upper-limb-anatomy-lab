"""Recover omitted 70–80 isotropic affine weights from archived bone definitions.
Strictly verify the resulting exact historical weight file SHA. No geometry extrapolation."""
from replay_p90_extension0500 import *
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
D=P('user-review-1222/2000/exact-topology')
s=float(J(D/'0-0-coords.json')['scale']);assert s==.00555
bcode=P('user-review-1222/0000/upper-source-gap.py').read_text().split('class Bone:')[1].split('M=lambda')[0]
exec(compile('class Bone:'+bcode,'original exact Bone class','exec'))
source=P('user-review-1222/0730/1900-p57-local-shear-static-contact.py').read_text()
# Original static triangle coordinate conversion and VTK signed-distance class.
ROOT=P('user-review-1222/2300/v7-code-fixture/dist');html=(ROOT/'compare-3d.html').read_text();st=html.index('const V57_MANIFEST=Object.freeze(')+len('const V57_MANIFEST=Object.freeze(');manifest=json.JSONDecoder().raw_decode(html[st:])[0]
exec(compile(source[source.index('class StaticBone(Bone):'):source.index('skip=[]')],'original exact static bone class','exec'))
names=J(P('recovery0100/work/1730-p90-trap-70-80-sequential-grouped-continuous-0-320-23-clavicle.json'))['checkedBones'];bones={n:Bone(n) for n in names[:3]}
for row in manifest:
 if row['id'] not in names[3:]:continue
 p=ROOT/'__trusted_atlas'/row['file'];b=p.read_bytes();assert len(b)==row['bytes'] and hashlib.sha1(('blob '+str(len(b))+'\0').encode()+b).hexdigest()==row['sha'];v,f=raw(p);bones[row['id']]=StaticBone(row['id'],v,f)
assert set(bones)==set(names);print('bones',list(bones),flush=True)
T=P('recovery1226-1730/work');O=T/'next80';p=O/'1730-p90-trap-70-80-initial.npz';m=O/'1730-p90-affine-raw-replay.json';r=J(m)
if not p.exists():initial(70,80,T/'1730-p90-trap-0-70-joined.npz',p,r['initialSHA'])
assert H(p)==r['initialSHA'];q0=np.load(p);A=q0['anglesDeg'];Q=q0['nodesWorldFloat32']
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);N=lambda v:np.linalg.norm(v,axis=-1);L=N(X[E[:,1]]-X[E[:,0]]);i,j=E.T;G=coo_matrix((np.r_[L,L],(np.r_[i,j],np.r_[j,i])),shape=(len(X),len(X))).tocsr();geo=dijkstra(G,indices=np.flatnonzero(C!=0),directed=False,min_only=True);ctr=X.mean(0)
def query(b,x):
 d=N(np.maximum(np.maximum(b.lo-x,x-b.hi),0));ii=np.flatnonzero(d<9)
 if len(ii):d[ii]=b.signed(x[ii])
 return d
clear=np.full(len(X),100.)
for st in [2240,2320,2400,2480,2560]:
 idx=np.searchsorted(A,st/32);assert A[idx]==st/32;q=Q[idx].astype(float)/s;rig=R[90,st]
 for n,b in bones.items():
  rr=rig.get(n);x=Rotation.from_quat(rr['q']).inv().apply(q-np.array(rr['p'])/s)+np.array(rr['rest'])/s if rr else q
  clear=np.minimum(clear,query(b,x))
 print(st,'remote',int((clear>=4).sum()),flush=True)
def smooth(t):t=np.clip(t,0,1);return t*t*(3-2*t)
weights=smooth((clear-4.)/4)*smooth((geo-3)/5);weights[C!=0]=0
wp=O/'1730-p90-affine-raw-weights.npz';np.savez_compressed(wp,weights=weights,center=ctr,sourceSHA=H(p),candidateSHA=r['candidateSHA']);print('exact weights',H(wp),r['weightsSHA'],flush=True);assert H(wp)==r['weightsSHA']
f=affine(p,m,wp,O/'1730-p90-trap-70-80-affine-raw.npz')
f=delta(f,O/'1730-p90-trap-70-80-sequential-delta.npz',O/'1730-p90-trap-70-80-sequential.npz')
f=delta(f,O/'1730-p90-trap-70-80-smallface-delta.npz',O/'1730-p90-trap-70-80-smallface.npz')
join(T/'1730-p90-trap-0-70-joined.npz',f,O/'1730-p90-trap-0-80-final-joined.npz',O/'1730-p90-trap-0-80-own-proof.json')
