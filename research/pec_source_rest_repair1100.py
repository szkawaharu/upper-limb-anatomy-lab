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
def fix_one(id):
 q=np.load(D/id/'source-raw-and-lift.npz');X=q['positionsMm'];Fa=q['faces'];pin=q['rawFixed0']|q['rawFixed1']
 E=np.sort(Fa[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);S=coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(len(X),len(X))).tocsr();n,L=connected_components(S,directed=False);ix=np.flatnonzero(L==0);m=np.full(len(X),-1,int);m[ix]=np.arange(len(ix));V=X[ix];F=m[Fa[L[Fa[:,0]]==0]];P0=pin[ix];otherF=Fa[L[Fa[:,0]]!=0];others=X[otherF]
 hits,unk,_=enumerate_pairs(V[F],V[F],F,F,True);assert hits and len(unk)==0;hits=sorted(hits)
 baseOther=enumerate_pairs(V[F],others)
 opts=[axis_opts(V[F[i]],V[F[j]])for i,j in hits]
 print('SOURCE_REPAIR_START',id,json.dumps({'pairs':hits,'options':[[float(x[0])for x in a]for a in opts],'otherPairs':len(baseOther[0])}),flush=True)
 edge=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 seed=np.unique(F[np.array(hits).ravel()]);R0=set(seed.tolist())
 # Restrict to local 2-ring source support around the directly implicated faces.
 for _ in range(2):R0.update(edge[np.isin(edge,list(R0)).any(1)].ravel().tolist())
 free=np.array(sorted(R0-set(np.flatnonzero(P0).tolist())),int);var=np.full(len(V),-1,int);var[free]=np.arange(len(free));nd=3*len(free)
 affected=np.flatnonzero(np.isin(F,free).any(1));ae=edge[np.isin(edge,free).any(1)];a0=area(V,F[affected]);e0=norm(V[ae[:,1]]-V[ae[:,0]])
 # Preserve sign/area and all unrelated source separations. Source-rest bones
 # use the original exact coordinates, dense changed face/edge samples.
 pverts=V[free];ps=np.concatenate([pverts,V[ae].mean(1),V[F[affected]].mean(1)])
 bond0={k:b.signed(ps,False,margin=.5)for k,b in bones}
 trials=[];best=None
 for trust in [.025,.06,.12,.25]:
  near=near_pairs(V[F[affected]],V[F],sat,2*np.sqrt(3)*trust+.005);pairs=set()
  for a,b in near:
   i,j=sorted((int(affected[a]),int(b)))
   if i!=j and not np.intersect1d(F[i],F[j]).size:pairs.add((i,j))
  # exact baseline separation oriented at source for all currently un-crossed pairs.
  protected=sorted(pairs-set(hits));baseC=[];baseR=[];baseV=[];baseB=[]
  def one_support(i,j,n,target,rc,cc,vc,bb):
   aa=F[i];ab=F[j];pa=V[aa]@n;pb=V[ab]@n
   for a in range(3):
    for b in range(3):
     k=len(bb);h=float(pa[a]-pb[b]-target);bb.append(h)
     for xyz in range(3):
      if var[aa[a]]>=0:rc.append(k);cc.append(3*var[aa[a]]+xyz);vc.append(-n[xyz])
      if var[ab[b]]>=0:rc.append(k);cc.append(3*var[ab[b]]+xyz);vc.append(n[xyz])
  if protected:
   pq=np.asarray(protected,int);gg,nn=sat(V[F[pq[:,0]]],V[F[pq[:,1]]])
   for (i,j),g,n in zip(protected,gg,nn):one_support(i,j,n,min(float(g),.0005),baseR,baseC,baseV,baseB)
  def linband(ids,gradient,value,lo,hi):
   for sign,limit in [(1,hi),(-1,-lo)]:
    k=len(baseB);baseB.append(float(limit-sign*value))
    for j,v in enumerate(ids):
     if var[v]>=0:
      for dim in range(3):baseR.append(k);baseC.append(3*var[v]+dim);baseV.append(sign*gradient[j,dim])
  for e,l in zip(ae,e0):
   unit=(V[e[1]]-V[e[0]])/l;linband(e,np.stack([-unit,unit]),l,.5*l,2*l)
  for j,a in zip(affected,a0):
   x=V[F[j]];u=x[1]-x[0];v=x[2]-x[0];n=np.cross(u,v)/(2*a);c1=.5*np.cross(v,n);c2=.5*np.cross(n,u);linband(F[j],np.stack([-c1-c2,c1,c2]),a,.5*a,2*a)
  # Add L1 variable constraints to minimize total source vertex motion.
  for sign in (1,-1):
   for j in range(nd):
    k=len(baseB);baseB.append(0.);baseR.extend([k,k]);baseC.extend([j,j+nd]);baseV.extend([sign,-1.])
  combinations=list(itertools.product(*[list(range(min(3,len(a))))for a in opts]));combinations.sort(key=lambda cc:sum(-opts[i][x][0]for i,x in enumerate(cc)))
  for combo in combinations[:18]:
   rr=baseR.copy();cc=baseC.copy();vv=baseV.copy();bb=baseB.copy()
   for ((i,j),o,k)in zip(hits,opts,combo):one_support(i,j,o[k][1],.0005,rr,cc,vv,bb)
   A=coo_matrix((vv,(rr,cc)),shape=(len(bb),2*nd)).tocsr();res=linprog(np.r_[np.zeros(nd),np.ones(nd)],A_ub=A,b_ub=np.array(bb),bounds=[(-trust,trust)]*nd+[(0.,trust)]*nd,method='highs',options={'time_limit':12})
   if not res.success:trials.append({'trust':trust,'axes':combo,'feasible':False,'status':int(res.status)});continue
   Y=V.copy();Y[free]+=res.x[:nd].reshape(-1,3);assert np.array_equal(Y[P0],V[P0])
   h,u,_=enumerate_pairs(Y[F],Y[F],F,F,True);cross=enumerate_pairs(Y[F],others)
   shapeA=area(Y,F[affected])/a0;shapeE=norm(Y[ae[:,1]]-Y[ae[:,0]])/e0
   v0=V[F[affected]];v1=Y[F[affected]];n0=np.cross(v0[:,1]-v0[:,0],v0[:,2]-v0[:,0]);n1=np.cross(v1[:,1]-v1[:,0],v1[:,2]-v1[:,0]);flips=int((np.einsum('ij,ij->i',n0,n1)<=0).sum())
   pnow=np.concatenate([Y[free],Y[ae].mean(1),Y[F[affected]].mean(1)]);bresult=[]
   for k,b in bones:
    dd=np.maximum(-b.signed(pnow,False,margin=.5),0)-np.maximum(-bond0[k],0)
    if dd.max()>.00001:bresult.append({'bone':k,'additionalOverPoint1':int((dd>.1).sum()),'maximum':float(max(0,dd.max()))})
   exact={'selfZero':not h and not u,'otherNoNew':not(cross[0]-baseOther[0])and not(cross[1]-baseOther[1]),'shape':bool(np.all((shapeA>=.5)&(shapeA<=2))and np.all((shapeE>=.5)&(shapeE<=2))and flips==0),'bone':all(x['additionalOverPoint1']==0 for x in bresult),'pinExact':bool(np.array_equal(Y[P0],V[P0]))}
   trial={'trust':trust,'axes':combo,'feasible':True,'objectiveL1':float(res.fun),'maxMoveMm':float(norm(Y-V).max()),'changedVertices':int((norm(Y-V)>1e-10).sum()),'self':len(h),'unresolved':len(u),'newOther':len(cross[0]-baseOther[0]),'areaRange':[float(shapeA.min()),float(shapeA.max())],'edgeRange':[float(shapeE.min()),float(shapeE.max())],'flips':flips,'volumeRatio':float(vol(Y,F)/vol(V,F)),'bone':bresult,'checks':exact}
   trials.append(trial);print('SOURCE_REPAIR_TRIAL',id,json.dumps(trial),flush=True)
   if all(exact.values())and (best is None or res.fun<best[0]):best=(res.fun,Y.copy(),trial)
  if best is not None:break
 report={'id':id,'sourceSelf':len(hits),'originalFixed':int(P0.sum()),'sourceMajorVertices':len(V),'sourceMajorFaces':len(F),'freeRegion':len(free),'trials':trials,'best':best[2]if best else None,'releaseReady':False}
 if best:
  Y=best[1];full=X.copy();full[ix]=Y;assert np.array_equal(full[pin],X[pin])
  out=O/(id+'-derived-rest-candidate.npz');np.savez_compressed(out,originalMm=X,candidateMm=full,faces=Fa,majorIndices=ix,majorFaces=F,pin=pin,sourceToCommon=q['sourceToCommon'])
  report['candidateSHA']=H(out.read_bytes())
 return report
rows=[]
for id in ['v60PecStern','v60PecClav']:
 rows.append(fix_one(id));(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
