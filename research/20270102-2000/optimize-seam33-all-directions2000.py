"""Numerical mathematical reference rotation from exact boundary affine
certificate. All source boundary/forced node pairs and all fully forced
tetra checked; this is a gauge only, not a bone motion or full-field proof.
"""
from pathlib import Path
from fractions import Fraction as Q
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
import numpy as np,json,gzip,itertools,sys,time
O=Path('../grid2000');cert=O/(sys.argv[1]if len(sys.argv)>1 else 'shared-boundary-exact2000.json.gz');q=json.loads(gzip.decompress(cert.read_bytes()));lo=np.array([float(Q(v))for v in q['lo']]);h=float(Q(q['h']));n=np.array(q['n']);node=np.indices(n).reshape(3,-1).T*h+lo
F={int(i):[float(Q(v))for v in b]for i,a,b in q['forms']if not a};ids=np.array(sorted(F));X=np.r_[node[ids],np.array([[float(Q(v))for v in a]for a,b in q['eq']])];Y=np.r_[np.array([F[i]for i in ids]),np.array([[float(Q(v))for v in b]for a,b in q['eq']])]
# All pairs of original exact material trace and uniquely fixed nodes.
i,j=np.triu_indices(len(X),1);xx=X[i]-X[j];yy=Y[i]-Y[j];rr=np.sum(xx*xx,1);sel=rr>1e-18;xx=xx[sel];yy=yy[sel];rr=np.sqrt(rr[sel]);xx/=rr[:,None];yy/=rr[:,None]
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
ia,ib=tetra_edges(n);m=np.zeros(len(node),bool);m[ids]=True;f=m[ia].all(1)&m[ib].all(1);ia=ia[f];ib=ib[f];P=np.zeros_like(node);P[ids]=[F[i]for i in ids];J0=J(P,ia,ib,h)
f0=np.load(O/'seam33-fixed-directions2000.npz');dims=f0['dim'];BB=f0['basis'];DD=f0['differentials']
def inspect(v):
 T=Rotation.from_rotvec(v).as_matrix();p=np.sum((xx@T.T)*yy,1);e0=[];sx=[];sy=[]
 for d in (1,2,3):
  b=BB[dims==d,:,:d];y=DD[dims==d,:,:d];M=b.transpose(0,2,1)@T.T@y;ev,V=np.linalg.eigh((M+M.transpose(0,2,1))*.5);u=V[:,:,0];e0.append(ev[:,0]);sx.append(np.einsum('nij,nj->ni',b,u));sy.append(np.einsum('nij,nj->ni',y,u))
 return p,np.concatenate(e0),(np.concatenate(sx),np.concatenate(sy))
def score(v):
 p,e,V=inspect(v);return float(min(p.min(),e.min()))
v=np.array(q['referenceRotation']);p,e,V=inspect(v);start=score(v);xs=[];ys=[];history=[];bestV=v.copy();best=start;ts=time.time()
for it in range(12):
 p,e,V=inspect(v);i=np.argpartition(p,min(120,len(p)-1))[:120];j=np.argpartition(e,min(60,len(e)-1))[:60];xs.extend(np.r_[xx[i],V[0][j]].tolist());ys.extend(np.r_[yy[i],V[1][j]].tolist());a=np.array(xs);b=np.array(ys)
 def cons(u):return np.sum((a@Rotation.from_rotvec(u[:3]).as_matrix().T)*b,1)-u[3]
 z=minimize(lambda u:-u[3],np.r_[v,min(p.min(),e.min())],method='SLSQP',constraints={'type':'ineq','fun':cons},bounds=[(-np.pi,np.pi)]*3+[(-2,2)],options={'maxiter':100,'ftol':1e-10})
 v=z.x[:3];p,e,V=inspect(v);val=float(min(p.min(),e.min()))
 if val>best:best=val;bestV=v.copy()
 rec=dict(iteration=it,estimated=float(z.x[3]),allPairMin=float(p.min()),allForcedTetMin=float(e.min()),allMin=val,cutCount=len(a),success=bool(z.success));history.append(rec);print(rec,flush=True)
 if z.x[3]-val<1e-6:break
p,e,V=inspect(bestV);r=dict(scope=__doc__,certificate=cert.name,anchors=len(X),pairs=len(xx),fullyForcedTets=len(J0),allFixedDirectionSubspaces=len(dims),start=start,best=float(best),bestRotation=bestV.tolist(),pairMin=float(p.min()),tetMin=float(e.min()),pairBelow005=int((p<.005).sum()),tetBelow005=int((e<.005).sum()),history=history,seconds=time.time()-ts,releaseReady=False)
(O/(cert.stem.replace('.json','')+'-all-direction-gauge.json')).write_text(json.dumps(r,indent=2)+'\n');print(r,flush=True)
