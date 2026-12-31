"""Warm start 171 from material-feasible 135 posterior chart via actual
humerus rigid transport. All inherited owner support values re-encoded
under measured 171 rig, no new source owners. Shape/monotone gate
independently checked before using as optimization seed."""
from pathlib import Path
import numpy as np,json,hashlib,itertools
from scipy.spatial.transform import Rotation
D=Path('../grid1400');R=Path('/tmp/stock-component1000');S=.00555;a=135;b=171;sr=json.load(open(R/'receipt.json'));p={x['angle']:x['meta']['bones']for x in sr['poses']if x['angle']in [a,b]};z=np.load(D/'deltpost-a135-h12-mix0.25-1900.npz');lo,n,h=z['lo'],z['n'],float(z['step']);node=np.indices(tuple(n)).reshape(3,-1).T*h+lo
def tx(X,j):
 q=p[j]['humerus'];return Rotation.from_quat(q['q']).apply(X-np.array(q['rest'])/S)+np.array(q['p'])/S
q=p[a]['humerus'];old=Rotation.from_quat(q['q']).inv().apply(z['field']-np.array(q['p'])/S)+np.array(q['rest'])/S;Y=tx(old,b);pin=z['pinHumerus'];ref=tx(node,b);err=float(np.max(np.abs(Y[pin]-ref[pin])));assert err<1e-10;Y[pin]=ref[pin]
RA=Rotation.from_quat(p[b]['scapula']['q']);RB=Rotation.from_quat(p[b]['humerus']['q']);T=(RB*Rotation.from_quat(p[a]['humerus']['q']).inv()).as_matrix()@z['referenceRotation']
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
ia,ib=tetra_edges(n);M=J(Y,ia,ib,h);m=met(M);Q=T.T@M;ev=np.linalg.eigvalsh((Q+Q.transpose(0,2,1))*.5)[:,0];m.update(monoMin=float(ev.min()),monoBad=int((ev<.012).sum()));print(m,flush=True)
if not(m['badTets']or m['monoBad']):
 np.savez_compressed(D/'deltpost-a171-h12-transport135-1900.npz',lo=lo,n=n,step=h,field=Y,referenceRotation=T,pinTrunk=np.empty(0,int),pinHumerus=pin)
