"""Audit permitted research-only local posterior node change relative
to exact frozen reference; preserve all true source owners. Report
actual decoded source geometry changes, not a visual or release pass."""
from pathlib import Path
import sys,numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid2100');a,b=sys.argv[1:3];x=np.load(D/(a+'.npz'));y=np.load(D/(b+'.npz'))
owners=np.union1d(x['pinScapula'],x['pinHumerus']);post=x['posteriorFrozenNodes'];rel=y['locallyReleasedPosteriorNodes'];assert np.array_equal(x['field'][owners],y['field'][owners])and not np.intersect1d(owners,rel).size
assert np.array_equal(x['field'][np.setdiff1d(post,rel)],y['field'][np.setdiff1d(post,rel)])
pos0=np.fromfile(D/(a+'-parts')/'v60DeltPost-decoded.bin','<f8').reshape(-1,3);pos1=np.fromfile(D/(b+'-parts')/'v60DeltPost-decoded.bin','<f8').reshape(-1,3);assert pos0.shape==pos1.shape
p=np.linalg.norm(pos0-pos1,axis=1)/.00555
out=dict(scope=__doc__,baseline=a,candidate=b,trueOwnerNodes=len(owners),locallyReleasedPosteriorNodes=len(rel),posteriorNodesUnchanged=int(np.array_equal(x['field'][post],y['field'][post])),posteriorVertexCount=len(p),movedVertices=int((p>0).sum()),movedOver0_1=int((p>.1).sum()),maxMm=float(p.max()),rmsMm=float(np.sqrt(np.mean(p*p))),releaseReady=False);(G/(b+'-postdeviation2100.json')).write_text(json.dumps(out,indent=2));print(out)
