"""Independently check all raw original LAT parent coverage, closed child edge incidence,
and grid-tetra membership against the exact C++ source partition. No posed geometry."""
from pathlib import Path
import numpy as np,json,hashlib,sys
C=Path('../grid0900/full-h3-part');P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));r=json.loads(Path('../logs0900/full-cut.log').read_text().splitlines()[-1]);H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
assert r['closedIncidence2'] and r['exactParentAreaAndEdgeSchedule'] and r['sourceParents']==227978
f=np.fromfile(C/'cut-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(C/'cut-parents.bin','<u4');tet=np.fromfile(C/'cut-tet.bin','<i4').reshape(-1,4)
assert len(f)==len(pa)==len(tet)==r['children'] and f.max()<113999+r['newVertices'] and np.array_equal(np.unique(pa),np.arange(227978))
# Independent uint64 unordered edge incidence, every edge exactly twice.
edge=np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1).astype('u8');key=(edge[:,0]<<32)|edge[:,1];del edge
key.sort();assert len(key)%2==0 and np.array_equal(key[::2],key[1::2]) and np.all(key[1:-1:2]!=key[2::2]);del key
z=np.load('../grid0700/full-h3-artificial-fixed-0900.npz');assert z['retained'][tuple(tet[:,:3].T)].all() and z['boundary'][tuple(tet[:,:3].T)].all() and (tet[:,3]<27).all()
for k in ['sourceFloat32','faces']:
 a=M['files'][k];assert H(P/a['file'])==a['sha256']
q={'scope':__doc__,'gridOrigin':[-21,-150,0],'stepMm':3,'gridDims':[65,136,37],'sourceGroups':list(range(9)),'sourceVertices':113999,'sourceParents':227978,'sourceSHA':M['files']['sourceFloat32']['sha256'],'sourceFacesSHA':M['files']['faces']['sha256'],'cppReceipt':r,'childFaces':len(f),'childVertices':113999+r['newVertices'],'allParentsCovered':True,'closedChildEdgeIncidence2':True,'tetMembershipMaskVerified':True,'files':{k:H(C/k)for k in ['cut-coords.txt','cut-faces.bin','cut-parents.bin','cut-tet.bin']},'releaseReady':False}
Path('research/20270101-0900/full-h3-source-partition0900.json').write_text(json.dumps(q,indent=2));print(q)
