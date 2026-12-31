"""Optimize mathematical monotonicity reference rotation of an existing
diagnostic field without moving any field point or bone. It may reduce
certificate basis failures, never changes material geometry."""
from pathlib import Path
import numpy as np,json,sys,itertools,hashlib
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
D=Path('../grid1400');G=Path('../grid2100');tag=sys.argv[1];z=np.load(D/(tag+'.npz'));Y=z['field'];T=z['referenceRotation'];n=z['n'];h=float(z['step'])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);ia,ib=tetra_edges(n);J0=J(Y,ia,ib,h);R=Rotation.from_matrix(T)
def eig(v,A):
 Q=(R*Rotation.from_rotvec(v)).as_matrix();M=Q.T@A;return np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0]
e=eig(np.zeros(3),J0);ids=np.flatnonzero(e<.1);rows=[]
for rad in [np.deg2rad(v)for v in [2,5,10,20]]:
 # Add any missed limiting tetra in successive cut passes.
 subset=ids.copy()
 for j in range(4):
  q=minimize(lambda v:-v[3],np.r_[np.zeros(3),e.min()-.01],method='SLSQP',bounds=[(-rad,rad)]*3+[(-2,2)],constraints=[{'type':'ineq','fun':lambda v:eig(v[:3],J0[subset])-v[3]},{'type':'ineq','fun':lambda v:rad**2-v[:3]@v[:3]}],options={'maxiter':80,'ftol':1e-9});ev=eig(q.x[:3],J0);add=np.flatnonzero(ev<q.x[3]-1e-8)
  if not len(add):break
  subset=np.union1d(subset,add)
 M=(R*Rotation.from_rotvec(q.x[:3])).as_matrix();rows.append(dict(angleLimit=float(rad*180/np.pi),rotDeg=float(np.linalg.norm(q.x[:3])*180/np.pi),success=bool(q.success),min=float(ev.min()),below005=int((ev<.005).sum()),rotation=M.tolist()));print(rows[-1],flush=True)
best=max(rows,key=lambda q:q['min']);out=dict(scope=__doc__,tag=tag,initialMin=float(e.min()),initialBelow005=int((e<.005).sum()),rows=rows,fieldSHA=hashlib.sha256(Y.tobytes()).hexdigest(),releaseReady=False);(G/(tag+'-reference-opt2100.json')).write_text(json.dumps(out,indent=2))
if best['min']>float(e.min()):
 name=tag+'-reference2100';d={k:z[k]for k in z.files};d['referenceRotation']=np.asarray(best['rotation']);np.savez_compressed(D/(name+'.npz'),**d)
