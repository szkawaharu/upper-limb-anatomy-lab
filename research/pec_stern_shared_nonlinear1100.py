"""Minimal source-rest repair of exact skipped-facet intersections.
Keep immutable original and all fixed source vertices; candidate is diagnostic
derived geometry, not an anatomical measurement or accepted posed muscle.
"""
from pathlib import Path
import numpy as np,json,itertools,hashlib,collections,vtk
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
R=Path('/tmp/v077-1100/modules');D=Path('/tmp/v077-1030/pec');O=Path('/tmp/v077-1100/tet-rest-repair');O.mkdir(exist_ok=True)
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
from fixed_neighbor_support1030 import near_pairs,axes_all
AT=Path('/workspace/scratch/b4651699ace7/user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555
bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
bones=[(x,Bone(f,identity))for x,f in [('clavicle','FMA13322.stl'),('humerus','FMA23130.stl'),('scapula','FMA13395.stl')]+[(x['id'],x['file'])for x in json.load(open(R/'bone-manifest.json'))]]
def area(V,F):return norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/2
def vol(V,F):
 p=V-V.mean(0);return np.einsum('ij,ij->i',p[F[:,0]],np.cross(p[F[:,1]],p[F[:,2]])).sum()/6
def axis_opts(A,B):
 d,n=axes_all(A[None],B[None]);out=[]
 for i in np.argsort(d[0])[::-1]:
  if not np.isfinite(d[0,i]):continue
  v=n[0,i]
  for u in [v,-v]:
   gap=float((A@u).min()-(B@u).max())
   if any(u@x[1]>.995 for x in out):continue
   out.append((gap,u.copy()))
 return sorted(out,key=lambda x:-x[0])[:4]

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

 
O=Path('/tmp/v077-1100/tet-rest-repair-shared-nonlinear');O.mkdir(exist_ok=True)
q=np.load('/tmp/v077-1100/tet-rest-repair/v60PecStern-derived-rest-candidate.npz')
X=q['originalMm'];V=q['candidateMm'];F=q['faces'];pin=q['pin'];I=q['majorIndices'];majorF=q['majorFaces'];im=np.isin(F,I).all(1)
target=[tuple(x)for x in audit(V,F)[0]['hits']];assert len(target)==4
edge=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
seed=np.unique(F[np.array(target).ravel()]);R0=set(seed.tolist())
for _ in range(1):R0.update(edge[np.isin(edge,list(R0)).any(1)].ravel().tolist())
free=np.array(sorted(R0-set(np.flatnonzero(pin).tolist())),int);var=np.full(len(V),-1,int);var[free]=np.arange(len(free));nd=3*len(free)
affected=np.flatnonzero(np.isin(F,free).any(1));ae=edge[np.isin(edge,free).any(1)];a0=area(X,F[affected]);e0=norm(X[ae[:,1]]-X[ae[:,0]])
sharedArea=np.unique(np.flatnonzero(np.isin(F,np.unique(F[affected])).any(1)));FF=F[sharedArea]
origSelf=enumerate_pairs(V[F],V[F],F,F,True);assert not any(im[i] and im[j] for i,j in origSelf[0]|origSelf[1]);print('existing nonmajor pairs',len(origSelf[0]),len(origSelf[1]),flush=True)
pverts=X[free];ps=np.concatenate([pverts,X[ae].mean(1),X[F[affected]].mean(1)])
bond0={k:b.signed(ps,False,margin=.5)for k,b in bones}
def shared_opts(i,j):
 a,b=F[i],F[j];o=np.intersect1d(a,b)[0];A=np.setdiff1d(a,[o]);B=np.setdiff1d(b,[o]);R=np.vstack([V[A]-V[o],V[o]-V[B]])
 # Maximize the minimum normal support among four oriented rays.
 R/=norm(R)[:,None];axes=np.concatenate([np.cross(R[:,None],R[None,:]).reshape(-1,3),R,R[:,None,:].__add__(R[None,:,:]).reshape(-1,3)])
 axes=axes[norm(axes)>1e-8];axes/=norm(axes)[:,None];axes=np.vstack([axes,-axes]);g=(R@axes.T).min(0);out=[]
 for z in np.argsort(g)[::-1]:
  n=axes[z];score=g[z]
  if any(n@x[0]>.95 for x in out):continue
  out.append((n,score))
  if len(out)>=5:break
 return o,A,B,out
opts=[shared_opts(i,j)for i,j in target]
print('regions',len(free),len(affected),len(sharedArea), 'target',target,'axis scores',[[float(y[1])for y in x[-1]]for x in opts],flush=True)

from scipy.optimize import minimize
# Jointly optimize unit separating normal for each shared-vertex pair
# and free source points; avoid committing guessed normal directions.
trials=[];best=None
N=len(free);M=len(opts);Fs=F[affected];s0=X[Fs];fn0=np.cross(s0[:,1]-s0[:,0],s0[:,2]-s0[:,0]);nrm0=norm(fn0)
def decode(z):
 Y=V.copy();Y[free]=X[free]+z[:nd].reshape(-1,3);ns=z[nd:].reshape(M,3);return Y,ns
def cons(z):
 Y,ns=decode(z);vals=[]
 for (o,A,B,_),n in zip(opts,ns):
  vals.extend((Y[A]-Y[o])@n-.0002);vals.extend((Y[o]-Y[B])@n-.0002)
 ah=area(Y,Fs)/a0;eh=norm(Y[ae[:,1]]-Y[ae[:,0]])/e0
 s=Y[Fs];fn=np.cross(s[:,1]-s[:,0],s[:,2]-s[:,0]);r=np.einsum('ij,ij->i',fn0,fn)/np.maximum(nrm0**2,1e-20)
 return np.r_[vals,ah-.5,2-ah,eh-.5,2-eh,r-.05]
def eq(z):
 ns=z[nd:].reshape(M,3);return (ns*ns).sum(1)-1
def obj(z):return float((z[:nd]**2).sum())
cs=list(itertools.product(*[range(min(4,len(x[-1]))) for x in opts]));cs.sort(key=lambda x:sum(-o[-1][i][1] for o,i in zip(opts,x)))
for trust in [.075,.15,.30]:
 for cmb in cs[:12]:
  z0=np.r_[(V[free]-X[free]).ravel(),np.array([o[-1][i][0] for o,i in zip(opts,cmb)]).ravel()]
  res=minimize(obj,z0,method='SLSQP',bounds=[(-trust,trust)]*nd+[(-1.,1.)]*(3*M),constraints=[{'type':'ineq','fun':cons},{'type':'eq','fun':eq}],options={'maxiter':120,'ftol':1e-10})
  if not res.success or cons(res.x).min()< -1e-8 or abs(eq(res.x)).max()>1e-8:
   print('SLSQP_FAIL',trust,cmb,res.message,float(cons(res.x).min()),flush=True);continue
  Y,ns=decode(res.x);a=audit(Y,FF);h=sum(len(x.get('hits',[]))for x in a);u=sum(len(x.get('uncertain',[]))for x in a)
  print('SLSQP_FEASIBLE',trust,cmb,'movement',norm(Y-X).max(),'localshared',h,u,flush=True)
  if h or u:continue
  Hh,Uu,_=enumerate_pairs(Y[F],Y[F],F,F,True)
  if Hh-origSelf[0] or Uu-origSelf[1] or any(im[i] and im[j] for i,j in Hh|Uu):
   print('SLSQP_NEW_NONADJ',len(Hh-origSelf[0]),len(Uu-origSelf[1]),flush=True);continue
  full=audit(Y,F)
  if any(len(z.get('hits',[]))or len(z.get('uncertain',[]))for z in full):continue
  pnow=np.concatenate([Y[free],Y[ae].mean(1),Y[F[affected]].mean(1)]);br=[]
  for k,b in bones:
   dd=np.maximum(-b.signed(pnow,False,margin=.5),0)-np.maximum(-bond0[k],0)
   br.append({'bone':k,'addOverPoint1':int((dd>.1).sum()),'max':float(max(0,dd.max()))})
  if any(x['addOverPoint1'] for x in br):continue
  ah=area(Y,F[affected])/a0;eh=norm(Y[ae[:,1]]-Y[ae[:,0]])/e0
  rep={'trust':trust,'combo':cmb,'maxMoveMm':float(norm(Y-X).max()),'changedVertices':int((norm(Y-X)>1e-10).sum()),'nonadjacent':len(Hh),'nonadjacentNew':len(Hh-origSelf[0]),'sharedHits':sum(len(z.get('hits',[]))for z in full),'sharedUnresolved':sum(len(z.get('uncertain',[]))for z in full),'areaRange':[float(ah.min()),float(ah.max())],'edgeRange':[float(eh.min()),float(eh.max())],'bone':br,'volumeRatio':float(vol(Y[I],majorF)/vol(X[I],majorF)),'objective':float(res.fun),'pinExact':bool(np.array_equal(Y[pin],X[pin])),'releaseReady':False}
  print('SHARED_ACCEPT',json.dumps(rep),flush=True);best=(Y,rep);break
 if best:break
if best:
 Y,rep=best;np.savez_compressed(O/'v60PecStern-derived-rest-candidate.npz',originalMm=X,candidateMm=Y,faces=F,majorIndices=I,majorFaces=majorF,pin=pin,sourceToCommon=q['sourceToCommon']);rep['sha']=H((O/'v60PecStern-derived-rest-candidate.npz').read_bytes())
(O/'receipt.json').write_text(json.dumps({'best':best[1]if best else None},indent=2))
