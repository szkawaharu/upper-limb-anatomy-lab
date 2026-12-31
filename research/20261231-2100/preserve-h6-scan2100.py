"""H6 nested checked posterior exact-surface support inside a common
middle/posterior grid. Necessary fixed owner/source pair and fully fixed
tet material/monotonicity tests; compare H12 without moving true owners."""
from pathlib import Path
import numpy as np,json,sys,hashlib
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
s=Path('research/20261231-2030/shared-midpost-chart2030.py').read_text()
exec(compile(s[:s.index('refs=[]')],'common-h6-source','exec'))
G=Path('../grid2100')
p='deltpost-a135-h6-mix0.25-1900-stockguard1900-screen1930-backtrack90-adaptive1930-quad2000-none-latest-t1-w0.05-m0.003-snapshot1000-atten3-2000-contact-priority2000-nested1930'
a=np.load(D/(p+'.npz'));P0=D/(p+'-part');xp=np.fromfile(P0/'deltpost-source-mm.bin','<f8').reshape(-1,3);xp=np.r_[xp,parts[1]['virtual']]
jp,wp=weights(xp,lo,n,h);used=np.unique(jp[wp>1e-12]);ii=np.rint((node[used]-a['lo'])/a['step']).astype(int);assert ((ii>=0)&(ii<a['n'])).all();ix=np.ravel_multi_index(ii.T,tuple(a['n']))
over=np.intersect1d(used,fixedGroups[0]);print('common nodes',N,'posterior frozen',len(used),'scapula nodes',len(fixedGroups[0]),'overlap',len(over),flush=True)
assert not len(over)
ol=np.intersect1d(used,fixedGroups[1]);assert np.max(np.abs(a['field'][ix[np.searchsorted(used,ol)]]-ownerRef[ol]))<1e-9
ownerRef[used]=a['field'][ix];fixed=np.union1d(fixed,used);free=np.setdiff1d(np.arange(N),fixed)
X=node[fixed];Y=ownerRef[fixed];ii,jj=np.triu_indices(len(X),1);dx=X[ii]-X[jj];dy=Y[ii]-Y[jj];den=(dx*dx).sum(-1);dx/=np.sqrt(den)[:,None];dy/=np.sqrt(den)[:,None]
grid=node.copy();grid[fixed]=Y;fv=np.zeros(N,bool);fv[fixed]=True;mask=fv[ia].all(1)&fv[ib].all(1);A0=J(grid,ia[mask],ib[mask],h);ref=Rotation.from_matrix(a['referenceRotation']);T0=ref.as_matrix()
def values(v):
 T=(ref*Rotation.from_rotvec(v)).as_matrix();p=np.einsum('ij,ij->i',dx,dy@T);M=T.T@A0;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];return p,ev,T
pv,ev,_=values(np.zeros(3));idx=np.flatnonzero(pv<.4);jc=np.flatnonzero(ev<.4);ratio=np.linalg.norm(dy,axis=1)
def cons(v):
 T=(ref*Rotation.from_rotvec(v[:3])).as_matrix();p=np.einsum('ij,ij->i',dx[idx],dy[idx]@T);M=T.T@A0[jc];e=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];return np.r_[p,e]-v[3]
rows=[]
for angle in [10,20,30]:
 rad=np.deg2rad(angle);q=minimize(lambda v:-v[3],np.r_[np.zeros(3),-.2],method='SLSQP',bounds=[(-rad,rad)]*3+[(-2,2)],constraints=[{'type':'ineq','fun':cons},{'type':'ineq','fun':lambda v:rad**2-v[:3]@v[:3]}],options={'maxiter':100,'ftol':1e-9});p1,e1,T1=values(q.x[:3]);rec=dict(maxAngle=angle,success=bool(q.success),rotationDeg=float(np.linalg.norm(q.x[:3])*180/np.pi),fixedPairMin=float(p1.min()),fullyFixedTetMin=float(e1.min()),pairsBelow005=int((p1<.005).sum()),tetsBelow005=int((e1<.005).sum()),referenceRotation=T1.tolist());rows.append(rec);print(rec,flush=True)
out=dict(scope=__doc__,fixedPosteriorNodes=len(used),middleScapulaNodes=len(fixedGroups[0]),allFixed=len(fixed),fixedPairs=len(dx),fullyFixedTets=int(mask.sum()),basePairMin=float(pv.min()),basePairBelow005=int((pv<.005).sum()),baseTetMin=float(ev.min()),fixedPairLengthRatio=[float(ratio.min()),float(ratio.max())],fixedPairRatioOutside=int(((ratio<.5)|(ratio>2)).sum()),fixedTetMaterial=met(A0),rows=rows,releaseReady=False);(G/'preserve-h6-scan2100.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
