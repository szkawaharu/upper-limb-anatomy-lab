"""Construct full lattice from an exact passing nested H3 ACTIVE
numerical scaffold and immutable H6 seed. An artificial fraction
is NOT a measured pose. Exact material/local-domain proof is
separate. No rejected field is reconstructed as accepted geometry."""
from pathlib import Path
import json,numpy as np,hashlib,importlib.util,sys
from scipy.spatial.transform import Rotation
H=lambda b:hashlib.sha256(b).hexdigest();G=Path('../grid0700');tag=sys.argv[1];out=sys.argv[2]
p=G/(tag+'-scaffold.npz');z=np.load(p);q=json.load(open(p.with_suffix('.json')));assert H(p.read_bytes())==q['fileSHA'] and H(z['activeField'].tobytes())==q['fieldSHA']and not q['metrics']['badTets']
if q['metrics']['localMonotoneBadTets']:
 assert q['fraction']==1 and tag=='lat135-g0-nested-mask0800';r0=json.load(open(Path('research/20270101-0800')/(tag+'-exact-retained-injectivity.json')));assert r0['allPassed'] and r0['actualPose']
c=G/'g0-refcut-seed0800.npz';cm=json.load(open(c.with_suffix('.json')));old=np.load(c);assert H(c.read_bytes())==q['seedFileSHA']==cm['fileSHA']
s=importlib.util.spec_from_file_location('m','research/20261231-1000/component-material1000.py');m=importlib.util.module_from_spec(s);s.loader.exec_module(m);g=m.p.g
lo=z['lo'];n=z['n'];h=3.;I=z['sourceIndices'];node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;J,W=g.weights(node,lo,old['n'],6.);Y=np.einsum('ij,ijk->ik',W,old['field'][J]);Y[z['activeNodes']]=z['activeField']
F=np.searchsorted(I,g.F[np.isin(g.F[:,0],I)]);occ,bound,receipt=m.o.occupancy(g.X0[I],F,lo,n,h);assert receipt['retainedSHA']==q['occupancy']['retainedSHA'] and receipt['boundarySHA']==q['occupancy']['boundarySHA']
j,w=g.weights(g.X[I],lo,n,h);assert np.isin(j[w>1e-14],z['activeNodes']).all();pos=(np.einsum('ij,ijk->ik',w,Y[j])*g.S).astype('<f4')
pin=g.ids[g.grp[g.ids]==0];po=g.owners[g.grp[g.ids]==0];t=float(q['fraction']);dest=g.X[pin].copy();rig=g.rigs[135];a=np.asarray(rig['humerus']['rest'])/g.S;b=np.asarray(rig['humerus']['p'])/g.S;rv=Rotation.from_quat(rig['humerus']['q']).as_rotvec();k=po==2
if t==1:dest[k]=g.transform(dest[k],2,rig)
else:dest[k]=Rotation.from_rotvec(rv*t).apply(dest[k]-a)+a+t*(b-a)
assert np.array_equal(pos[np.searchsorted(I,pin)],(dest*g.S).astype('<f4'))
ref=np.array(json.load(open('research/20270101-0730/lat135-g0-reference-cut0730.json'))['newReferenceEndpoint']);ref=(1-t)*np.eye(3)+t*ref
p=G/(out+'.npz');np.savez_compressed(p,lo=lo,n=n,step=h,field=Y,sourceIndices=I,position=pos,retained=occ,boundary=bound,referenceRotation=ref)
r=dict(scope=__doc__,group=0,mode='fixed',sourceGroups=list(range(7)),angle=135 if t==1 else None,reached=t,actualPose=t==1,artificialNumericalStage=t!=1,seedFileSHA=q['seedFileSHA'],scaffoldFileSHA=q['fileSHA'],fieldSHA=H(Y.tobytes()),fileSHA=H(p.read_bytes()),positionSHA=H(pos.tobytes()),ambientGlobalMonotoneCertified=False,releaseReady=False)
if q['metrics']['localMonotoneBadTets']:assert r['fileSHA']==r0['fileSHA'] and r['fieldSHA']==r0['fieldSHA']
p.with_suffix('.json').write_text(json.dumps(r,indent=2));print(out,t,r['fileSHA'])
