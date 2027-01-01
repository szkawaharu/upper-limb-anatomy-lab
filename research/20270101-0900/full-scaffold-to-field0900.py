"""Reconstruct complete common H3 field from passing original LAT active scaffold.
For artificial stages the pose parameter is continuation only, NOT a measured joint angle.
Inactive nodes are the source lattice, not claimed material or ambient global monotonicity.
Exact source occupancy, all true owners, and input hashes must match."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,gzip
from scipy.spatial.transform import Rotation
P=Path(sys.argv[1]); mode=sys.argv[2];O=Path(sys.argv[3]);assert mode in ['fixed','slide']
H=lambda b:hashlib.sha256(b).hexdigest();q=json.load(open(P.with_suffix('.json')));z=np.load(P)
assert H(P.read_bytes())==q['fileSHA'] and H(z['activeField'].tobytes())==q['fieldSHA'] and q['sourceGroups']==list(range(9)) and not q['releaseReady']
x=q['metrics'];assert not(x['badTets'] or x['localMonotoneBadTets'] or x['boneGuard']['violations'] or x['boneGuard']['uncertain'] or x['guard']['patchGapCount'] or x['guard']['signedDepthCount'])
s=importlib.util.spec_from_file_location('m','research/20261231-1000/component-material1000.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m);g=m.p.g
lo=z['lo'];n=z['n'];h=3.;I=z['sourceIndices'];assert np.array_equal(I,np.arange(len(g.X))) and len(I)==113999
node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;Y=node.copy();A=z['activeNodes'];Y[A]=z['activeField']
occ,bound,r=m.o.occupancy(g.X0,g.F,lo,n,h);assert r['retainedSHA']==q['occupancy']['retainedSHA'] and r['boundarySHA']==q['occupancy']['boundarySHA'] and r['retainedMaterialOrAmbiguousCells']==26776
j,w=g.weights(g.X,lo,n,h);assert np.isin(j[w>1e-14],A).all();pos=(np.einsum('ij,ijk->ik',w,Y[j])*g.S).astype('<f4')
ss=np.ones(len(g.ids),bool) if mode=='fixed' else g.owners!=1;pin=g.ids[ss];po=g.owners[ss];assert len(pin)==(877 if mode=='fixed' else 839)
t=float(q['fraction']);dest=g.X[pin].copy();rig=g.rigs[135]
for k,nm in [(1,'scapula'),(2,'humerus')]:
 i=po==k;a=np.asarray(rig[nm]['rest'])/g.S;b=np.asarray(rig[nm]['p'])/g.S;rv=Rotation.from_quat(rig[nm]['q']).as_rotvec()
 if t==1:dest[i]=g.transform(dest[i],k,rig)
 else:dest[i]=Rotation.from_rotvec(rv*t).apply(dest[i]-a)+a+t*(b-a)
assert np.array_equal(pos[pin],(dest*g.S).astype('<f4'))
ref=np.array(next(r['reference']for r in json.load(gzip.open('research/20270101-0700/lat135-common-reference0700.json.gz'))['rows']if r['mode']==mode));R=(1-t)*np.eye(3)+t*ref
np.savez_compressed(O,lo=lo,n=n,step=h,field=Y,sourceIndices=I,position=pos,retained=occ,boundary=bound,referenceRotation=R)
out=dict(scope=__doc__,group=0,mode=mode,sourceGroups=list(range(9)),actualPose=t==1,artificialNumericalStage=t!=1,angle=135 if t==1 else None,reached=t,scaffoldFileSHA=q['fileSHA'],activeFieldSHA=q['fieldSHA'],fieldSHA=H(Y.tobytes()),fileSHA=H(O.read_bytes()),positionSHA=H(pos.tobytes()),truePins=len(pin),originalPinFloat32Exact=True,ambientGlobalMonotoneCertified=False,releaseReady=False)
O.with_suffix('.json').write_text(json.dumps(out,indent=2));print(O,t,out['fileSHA'])
