"""Independent Bernstein-hull proof diagnostics for linear interpolation
of exact sampled F32 native geometry. This is not certification of the
actual nonlinear bone/attachment trajectory. Near-zero unresolved
polynomials are not passed. Compare all changed source face/edge IDs."""
import numpy as np,json,hashlib,time
from pathlib import Path
from math import comb
exec(Path('../../work0900/results/material-admm0900.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work0930/results');P=OUT/'temporal-area-knots'
meta=json.load(open(OUT/'guard-temporal-area-full0930.json'));rows=meta['rows'];n=len(rest)
# All candidates and baselines read and verified using independently
# computed exact F32 array hashes from the full-node sampled audit.
A=[];B=[];act=np.zeros(n,bool)
for r in rows:
 a=np.fromfile(P/f"base-{r['angle']:g}.f32",'<f4').reshape(-1,3);b=np.fromfile(P/f"candidate-{r['angle']:g}.f32",'<f4').reshape(-1,3);assert H(a.tobytes())==r['baseSHA'] and H(b.tobytes())==r['candidateSHA'];act|=np.any(a!=b,1);A.append(a);B.append(b)
F=Ffull[np.any(act[Ffull],1)];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Q,ar=basis(rest,F);le=N(rest[E[:,1]]-rest[E[:,0]])
# Bernstein coefficient products, degree 2*2=4.
def mul(a,b):
 n=a.shape[1]-1;m=b.shape[1]-1;c=np.zeros((len(a),n+m+1))
 for i in range(n+1):
  for j in range(m+1):c[:,i+j]+=a[:,i]*b[:,j]*comb(n,i)*comb(m,j)/comb(n+m,i+j)
 return c
def split(c):
 l=[c[:,0]];r=[c[:,-1]];x=c
 while x.shape[1]>1:
  x=(x[:,:-1]+x[:,1:])*.5;l.append(x[:,0]);r.append(x[:,-1])
 return np.column_stack(l),np.column_stack(r[::-1])
def signs(c,depth=10):
 # Nonnegative entire curve: sufficient Bernstein hull. Negative endpoints
 # or midpoint at any subdivision disprove it. Numerical reserve relative
 # to original coefficient magnitude; unresolved at max depth stays unknown.
 tol=1e-10*np.maximum(1,np.max(abs(c),1));state=np.ones(len(c),np.int8);unc=np.zeros(len(c),bool);stack=[(np.arange(len(c)),c,0)]
 while stack:
  ix,d,k=stack.pop();live=state[ix]>=0;ix=ix[live];d=d[live];tt=tol[ix]
  if not len(ix):continue
  passed=d.min(1)>=tt
  ix=ix[~passed];d=d[~passed];tt=tt[~passed]
  if not len(ix):continue
  l,r=split(d);neg=np.minimum(np.minimum(d[:,0],d[:,-1]),l[:,-1])< -tt
  state[ix[neg]]=-1;ix=ix[~neg];l=l[~neg];r=r[~neg]
  if k==depth:unc[ix]=True
  elif len(ix):stack.append((ix,l,k+1));stack.append((ix,r,k+1))
 state[(state==1)&unc]=0;return state
def intersect(xs):
 X=np.stack(xs);return np.where((X<0).any(0),-1,np.where((X==0).any(0),0,1)).astype(np.int8)
def gram(a,b):
 u=a[...,:,0];v=a[...,:,1];U=b[...,:,0];V=b[...,:,1];dot=lambda a,b:np.einsum('ij,ij->i',a,b)
 g=np.c_[dot(u,u),dot(u,U),dot(U,U)];h=np.c_[dot(v,v),dot(v,V),dot(V,V)];k=np.c_[dot(u,v),(dot(u,V)+dot(U,v))/2,dot(U,V)];return g,h,k
def classify(v0,v1):
 x=v0.astype(float)/S;y=v1.astype(float)/S
 j0=jgrad(x,F,Q);j1=jgrad(y,F,Q);g,h,k=gram(j0,j1);det=mul(g,h)-mul(k,k);tr=mul(g+h,np.ones_like(g));
 # PSD of both G-.25I and 4I-G. Both principal diagonal constraints
 # and determinant constraint suffice for the two eigenvalue bounds.
 direction=intersect([signs(g-.25),signs(h-.25),signs(4-g),signs(4-h),signs(det-.25*tr+.25**2),signs(det-4*tr+16)])
 area=intersect([signs(det-.25),signs(4-det)])
 a=(x[E[:,1]]-x[E[:,0]])/le[:,None];b=(y[E[:,1]]-y[E[:,0]])/le[:,None];g=np.c_[np.einsum('ij,ij->i',a,a),np.einsum('ij,ij->i',a,b),np.einsum('ij,ij->i',b,b)]
 edge=intersect([signs(g-.25),signs(4-g)]);return direction,area,edge
# Independent fixtures, including a polynomial with good endpoints and
# negative center, and a tangential zero left uncertain rather than passed.
fixture=np.array([[1,1,1],[1,-2,1],[.25,-.25,.25],[-1,1,1]],float)
assert signs(fixture).tolist()==[1,-1,0,-1]
out=[]
for i in range(len(rows)-1):
 a=classify(A[i],A[i+1]);b=classify(B[i],B[i+1]);v={'from':rows[i]['angle'],'to':rows[i+1]['angle']}
 for k,x,y in zip(['direction','area','edge'],a,b):
  v[k]={'basePass':int((x==1).sum()),'baseFail':int((x==-1).sum()),'baseUnresolved':int((x==0).sum()),'candidatePass':int((y==1).sum()),'candidateFail':int((y==-1).sum()),'candidateUnresolved':int((y==0).sum()),'newProvenFail':int(((x==1)&(y==-1)).sum()),'newUnresolved':int(((x==1)&(y==0)).sum()),'removedProvenFail':int(((x==-1)&(y==1)).sum())}
 print(json.dumps(v),flush=True);out.append(v)
(OUT/'guard-area-chord-bernstein0930.json').write_text(json.dumps({'scope':'Linear chord between exact sampled geometry only; floating numerical Bernstein diagnostic with reserve, not certificate of actual nonlinear motion, contacts or fixed attachments between knots.','changedVertices':int(act.sum()),'changedFaces':len(F),'edges':len(E),'rows':out,'releaseReady':False},indent=2))
