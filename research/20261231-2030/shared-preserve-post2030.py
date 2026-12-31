"""Necessary feasibility for a common middle/posterior map preserving
all already checked posterior source-cell coordinates exactly and middle
scapula/humerus true pin groups. Compare global monotonicity references;
does not fit or move any source owner, and no adoption."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys,time
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
D=Path('../grid1400');G=Path('../grid2030')
p='deltpost-a135-h12-mix0.25-1900-stockguard1900-screen1930-backtrack90-adaptive1930-quad2000-none-latest-t1-w0.05-m0.003-snapshot1000-atten3-2000-contact-priority2000'
a=np.load(D/(p+'.npz'));b=np.load(D/'shared-midpost-a135-h12-p000-m0.5-2030-stage001.npz')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
P=D/'shared-midpost-a135-h12-p000-m0.5-2030-stage001-parts';x=np.fromfile(P/'v60DeltPost-source-mm.bin','<f8').reshape(-1,3);j,w=weights(x,b['lo'],b['n'],float(b['step']));used=np.unique(j[w>1e-12])
coords=np.indices(tuple(b['n'])).reshape(3,-1).T*b['step']+b['lo'];i=np.rint((coords[used]-a['lo'])/a['step']).astype(int);assert ((i>=0)&(i<a['n'])).all();ix=np.ravel_multi_index(i.T,tuple(a['n']));assert not np.intersect1d(used,b['pinScapula']).size;fixed=np.r_[used,b['pinScapula']];X=coords[fixed];Y=np.r_[a['field'][ix],b['field'][b['pinScapula']]];ii,jj=np.triu_indices(len(X),1);dx=X[ii]-X[jj];dy=Y[ii]-Y[jj];den=(dx*dx).sum(-1);dx/=np.sqrt(den)[:,None];dy/=np.sqrt(den)[:,None]
grid=coords.copy();grid[fixed]=Y;ia,ib=tetra_edges(b['n']);fv=np.zeros(len(coords),bool);fv[fixed]=True;mask=fv[ia].all(1)&fv[ib].all(1);A0=J(grid,ia[mask],ib[mask],float(b['step']));ref=Rotation.from_matrix(a['referenceRotation']);T0=ref.as_matrix()
def values(v,full=False):
 T=(ref*Rotation.from_rotvec(v)).as_matrix();p=np.einsum('ij,ij->i',dx,dy@T);M=T.T@A0;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];return p,ev,T
pv,ev,_=values(np.zeros(3));# select all constraints near lower bound and evaluate full after solve
idx=np.flatnonzero(pv<.35);jc=np.flatnonzero(ev<.35)
def cons(v):
 T=(ref*Rotation.from_rotvec(v[:3])).as_matrix();p=np.einsum('ij,ij->i',dx[idx],dy[idx]@T);M=T.T@A0[jc];e=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];return np.r_[p,e]-v[3]
rows=[]
for angle in [5,10,20,30,45,60]:
 rad=np.deg2rad(angle);q=minimize(lambda v:-v[3],np.r_[np.zeros(3),-.2],method='SLSQP',bounds=[(-rad,rad)]*3+[(-2,2)],constraints=[{'type':'ineq','fun':cons},{'type':'ineq','fun':lambda v:rad**2-v[:3]@v[:3]}],options={'maxiter':100,'ftol':1e-9});p1,e1,T1=values(q.x[:3]);rec=dict(maxAngle=angle,success=bool(q.success),rotationDeg=float(np.linalg.norm(q.x[:3])*180/np.pi),fixedPairMin=float(p1.min()),fullyFixedTetMin=float(e1.min()),pairsBelow005=int((p1<.005).sum()),tetsBelow005=int((e1<.005).sum()),referenceRotation=T1.tolist());rows.append(rec);print(rec,flush=True)
out=dict(scope=__doc__,fixedPosteriorNodes=len(used),middleScapulaNodes=len(b['pinScapula']),fixedPairs=len(dx),fullyFixedTets=int(mask.sum()),basePairMin=float(pv.min()),basePairBelow005=int((pv<.005).sum()),baseTetMin=float(ev.min()),rows=rows,releaseReady=False)
(G/'shared-preserve-post2030.json').write_text(json.dumps(out,indent=2))
