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

 
O=Path('/tmp/v077-1100/tet-rest-repair-shared2');O.mkdir(exist_ok=True)
q=np.load('/tmp/v077-1100/tet-rest-repair/v60PecStern-derived-rest-candidate.npz')
X=q['originalMm'];V=q['candidateMm'];F=q['faces'];pin=q['pin'];I=q['majorIndices'];majorF=q['majorFaces'];im=np.isin(F,I).all(1)
target=[tuple(x)for x in audit(V,F)[0]['hits']];assert len(target)==4
edge=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
seed=np.unique(F[np.array(target).ravel()]);R0=set(seed.tolist())
for _ in range(2):R0.update(edge[np.isin(edge,list(R0)).any(1)].ravel().tolist())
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
trials=[];best=None
for trust in [.025,.06,.12,.20,.30]:
 near=near_pairs(V[F[affected]],V[F],sat,2*np.sqrt(3)*trust+.005);pairs=set()
 for a,b in near:
  i,j=sorted((int(affected[a]),int(b)))
  if i!=j and not np.intersect1d(F[i],F[j]).size:pairs.add((i,j))
 pp=np.asarray(sorted(pairs),int);gg,nn=sat(V[F[pp[:,0]]],V[F[pp[:,1]]]);baseR=[];baseC=[];baseV=[];baseB=[]
 def constraint(a,b,n,gap,rr,cc,vv,bb):
  k=len(bb);bb.append(float((V[a]-V[b])@n-gap))
  for xyz in range(3):
   if var[a]>=0:rr.append(k);cc.append(3*var[a]+xyz);vv.append(-n[xyz])
   if var[b]>=0:rr.append(k);cc.append(3*var[b]+xyz);vv.append(n[xyz])
 for (i,j),g,n in zip(pp,gg,nn):
  if g<.001:continue
  for a in F[i]:
   for b in F[j]:constraint(a,b,n,min(float(g),.0003),baseR,baseC,baseV,baseB)
 def linband(ids,gradient,value,lo,hi):
  for sign,limit in [(1,hi),(-1,-lo)]:
   k=len(baseB);baseB.append(float(limit-sign*value))
   for j,v in enumerate(ids):
    if var[v]>=0:
     for dim in range(3):baseR.append(k);baseC.append(3*var[v]+dim);baseV.append(sign*gradient[j,dim])
 for e,l in zip(ae,e0):
  d=V[e[1]]-V[e[0]];ln=norm(d);u=d/ln;linband(e,np.stack([-u,u]),ln,.5*l,2*l)
 for j,a in zip(affected,a0):
  t=V[F[j]];u=t[1]-t[0];w=t[2]-t[0];cr=np.cross(u,w);ar=norm(cr)/2;n=cr/(2*ar);c1=.5*np.cross(w,n);c2=.5*np.cross(n,u);linband(F[j],np.stack([-c1-c2,c1,c2]),ar,.5*a,2*a)
 for sign in [1,-1]:
  for j in range(nd):
   k=len(baseB);baseB.append(0.);baseR.extend([k,k]);baseC.extend([j,j+nd]);baseV.extend([sign,-1.])
 cs=list(itertools.product(*[range(len(x[-1]))for x in opts]));cs.sort(key=lambda x:sum(-o[-1][i][1] for o,i in zip(opts,x)))
 for cmb in cs[:180]:
  rr=baseR.copy();cc=baseC.copy();vv=baseV.copy();bb=baseB.copy()
  for o,i in zip(opts,cmb):
   z,A,B,choices=o;n=choices[i][0]
   for a in A:constraint(a,z,n,.0001,rr,cc,vv,bb)
   for b in B:constraint(z,b,n,.0001,rr,cc,vv,bb)
  mat=coo_matrix((vv,(rr,cc)),shape=(len(bb),2*nd)).tocsr();res=linprog(np.r_[np.zeros(nd),np.ones(nd)],A_ub=mat,b_ub=bb,bounds=[(-trust,trust)]*nd+[(0,trust)]*nd,method='highs',options={'time_limit':5})
  if not res.success:continue
  Y=V.copy();Y[free]+=res.x[:nd].reshape(-1,3);assert np.array_equal(Y[pin],X[pin]);a=audit(Y,FF);h=sum(len(x.get('hits',[]))for x in a);u=sum(len(x.get('uncertain',[]))for x in a)
  if h or u:trials.append({'trust':trust,'combo':cmb,'localSharedHits':h,'localUnresolved':u});continue
  ah=area(Y,F[affected])/a0;eh=norm(Y[ae[:,1]]-Y[ae[:,0]])/e0;v0=X[F[affected]];v1=Y[F[affected]];n0=np.cross(v0[:,1]-v0[:,0],v0[:,2]-v0[:,0]);n1=np.cross(v1[:,1]-v1[:,0],v1[:,2]-v1[:,0])
  if (ah<.5).any()or(ah>2).any()or(eh<.5).any()or(eh>2).any()or(np.einsum('ij,ij->i',n0,n1)<=0).any():continue
  Hh,Uu,_=enumerate_pairs(Y[F],Y[F],F,F,True)
  if Hh-origSelf[0] or Uu-origSelf[1] or any(im[i] and im[j] for i,j in Hh|Uu):continue
  full=audit(Y,F)
  if any(len(z.get('hits',[]))or len(z.get('uncertain',[]))for z in full):continue
  pnow=np.concatenate([Y[free],Y[ae].mean(1),Y[F[affected]].mean(1)]);br=[]
  for k,b in bones:
   dd=np.maximum(-b.signed(pnow,False,margin=.5),0)-np.maximum(-bond0[k],0)
   br.append({'bone':k,'addOverPoint1':int((dd>.1).sum()),'max':float(max(0,dd.max()))})
  if any(x['addOverPoint1'] for x in br):continue
  rep={'trust':trust,'combo':cmb,'maxMoveMm':float(norm(Y-X).max()),'changedVertices':int((norm(Y-X)>1e-10).sum()),'nonadjacent':len(Hh),'nonadjacentNew':len(Hh-origSelf[0]),'sharedHits':sum(len(z.get('hits',[]))for z in full),'sharedUnresolved':sum(len(z.get('uncertain',[]))for z in full),'areaRange':[float(ah.min()),float(ah.max())],'edgeRange':[float(eh.min()),float(eh.max())],'bone':br,'volumeRatio':float(vol(Y[I],majorF)/vol(X[I],majorF)),'objective':float(res.fun),'pinExact':True,'releaseReady':False}
  print('SHARED_ACCEPT',json.dumps(rep),flush=True);best=(Y,rep);break
 if best:break
 print('TRUST_DONE',trust,len(trials),flush=True)
if best:
 Y,rep=best;np.savez_compressed(O/'v60PecStern-derived-rest-candidate.npz',originalMm=X,candidateMm=Y,faces=F,majorIndices=I,majorFaces=majorF,pin=pin,sourceToCommon=q['sourceToCommon']);rep['sha']=H((O/'v60PecStern-derived-rest-candidate.npz').read_bytes())
(O/'receipt.json').write_text(json.dumps({'trials':trials,'best':best[1]if best else None},indent=2))
