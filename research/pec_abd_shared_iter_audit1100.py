"""Shared feature source mesh audit: test whether adjacent triangle cones overlap
beyond common vertex or edge. Float64 geometric diagnostic with near-coplanarity band."""
from pathlib import Path
import numpy as np,json,itertools
from collections import defaultdict
D=Path('/tmp/v077-1100/tet-rest-repair')
def audit(V,F):
 adj=defaultdict(list)
 for i,t in enumerate(F):
  for j in t:adj[int(j)].append(i)
 pp=set()
 for fs in adj.values():
  for i,j in itertools.combinations(fs,2):pp.add((i,j))
 p=np.array(sorted(pp));S=(F[p[:,0],:,None]==F[p[:,1],None,:]);cnt=S.sum((1,2));rows=[]
 norm=lambda X:np.linalg.norm(X,axis=-1)
 # Degenerate triangles and duplicate faces separately.
 def cone(U,d):
  g=np.einsum('nki,nli->nkl',U,U);rhs=np.einsum('nki,ni->nk',U,d);det=g[:,0,0]*g[:,1,1]-g[:,1,0]**2
  coeff=np.array([g[:,1,1]*rhs[:,0]-g[:,0,1]*rhs[:,1],g[:,0,0]*rhs[:,1]-g[:,1,0]*rhs[:,0]]).T/np.maximum(det,1e-50)[:,None]
  reconstruction=np.einsum('nki,nk->ni',U,coeff)
  return (coeff>=-1e-9).all(1)&(norm(reconstruction-d)<1e-8)&(det>1e-18),(det<=1e-18)
 for k in [1,2,3]:
  ids=np.flatnonzero(cnt==k);P=p[ids];A=F[P[:,0]];B=F[P[:,1]];s=S[ids];shared=np.sort(np.where(s.any(2),A,-1),axis=1)[:,-k:]
  if k==3:
   rows.append({'shared':3,'pairs':len(ids),'duplicate':P.tolist()});continue
  if k==2:
   a=A[~s.any(2)].reshape(-1);b=B[~s.any(1)].reshape(-1);o=V[shared[:,0]];e=V[shared[:,1]]-o;e/=np.maximum(norm(e),1e-30)[:,None];u=V[a]-o;v=V[b]-o;u-=np.einsum('ni,ni->n',u,e)[:,None]*e;v-=np.einsum('ni,ni->n',v,e)[:,None]*e
   bad=(norm(u)<1e-10)|(norm(v)<1e-10);u/=np.maximum(norm(u),1e-30)[:,None];v/=np.maximum(norm(v),1e-30)[:,None];sin=norm(np.cross(u,v));dot=np.einsum('ni,ni->n',u,v)
   hit=(sin<=1e-10)&(dot>0)&~bad;unc=((sin>1e-10)&(sin<1e-7)&(dot>0))|bad
  else:
   o=V[shared[:,0]];U=V[A[~s.any(2)].reshape(-1,2)]-o[:,None];W=V[B[~s.any(1)].reshape(-1,2)]-o[:,None]
   n=np.cross(U[:,0],U[:,1]);m=np.cross(W[:,0],W[:,1]);bad=(norm(n)<1e-10)|(norm(m)<1e-10);n/=np.maximum(norm(n),1e-30)[:,None];m/=np.maximum(norm(m),1e-30)[:,None];d=np.cross(n,m);sin=norm(d);d/=np.maximum(sin,1e-30)[:,None]
   hit=np.zeros(len(P),bool);unc=bad.copy()
   for sign in [1,-1]:
    a,x=cone(U,d*sign);b,y=cone(W,d*sign);hit|=a&b&(sin>=1e-7);unc|=x|y
   # Coplanar cones overlap iff a boundary ray of one lies in the other.
   cop=sin<=1e-10;near=(sin>1e-10)&(sin<1e-7);unc|=near
   for j in [0,1]:
    a=U[:,j]/np.maximum(norm(U[:,j]),1e-30)[:,None];b=W[:,j]/np.maximum(norm(W[:,j]),1e-30)[:,None]
    q,x=cone(W,a);r,y=cone(U,b);hit|=cop&(q|r);unc|=x|y
   hit&=~bad
  rows.append({'shared':k,'pairs':len(P),'hits':P[hit].tolist(),'uncertain':P[unc].tolist()})
 return rows

from pathlib import Path as P
G=P('/tmp/v077-1030/pec/v60PecAbd');q=np.load(G/'source-raw-and-lift.npz');t=np.load(G/'component0-exact-tets.npz');F=q['faces'];I=t['boundaryIndices']
paths={'source':q['positionsMm'],'bestLP':np.load('/tmp/v077-1100/abd-fixed/lp-diagnostic-improved.npz')['nodesMm'][I],'marginLP':np.load('/tmp/v077-1100/abd-fixed-margin-iter/lp-diagnostic-improved.npz')['nodesMm'][I],'marginStart':np.load('/tmp/v077-1030/pecvol-margin-diagnostic.npz')['nodesMm'][I]}
rows={k:audit(V,F)for k,V in paths.items()}
for k,v in rows.items():print(k,[(x['shared'],len(x.get('hits',[])),len(x.get('uncertain',[])))for x in v])
base=rows['marginStart'];diff={}
for k in ['bestLP','marginLP']:
 diff[k]=[]
 for br,nr in zip(base,rows[k]):
  h0=set(map(tuple,br.get('hits',[])));h1=set(map(tuple,nr.get('hits',[])));u0=set(map(tuple,br.get('uncertain',[])));u1=set(map(tuple,nr.get('uncertain',[])));diff[k].append({'shared':br['shared'],'newHits':sorted(h1-h0),'removedHits':sorted(h0-h1),'newUncertain':sorted(u1-u0)})
 print(k,[(r['shared'],len(r['newHits']),len(r['removedHits']),len(r['newUncertain']))for r in diff[k]])
(P('/tmp/v077-1100/abd-shared-iter-audit.json')).write_text(json.dumps({'rows':rows,'relative':diff},indent=2))
