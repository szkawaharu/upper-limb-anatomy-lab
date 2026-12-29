"""Single raw closed abdominal pectoralis material continuation, fixed original insertion.
Soft source-weight-squared target is explicitly diagnostic. Static numerical continuation,
not a joint-angle/clinical solution; actual bone and chest/lat contact independently checked.
"""
from pathlib import Path as P
import numpy as np,json,hashlib,time,re,vtk
from scipy.spatial.transform import Rotation,Slerp
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from determinant_guard0930 import determinant_coefficients,positive_segment,optimize_guarded,EPS
from surface_shape_barrier0900 import SurfaceShapeBarrier
from fixed_neighbor_support1030 import FixedSurfaceSupport
from bone_obstacle0900 import BoneObstacle
R=P('/tmp/v077-1100/modules');D=P('/tmp/v077-1030/gap');G=P('/tmp/v077-1030/pec');O=P('/tmp/v077-1100/abd-fixed-margin-iter');O.mkdir(parents=True,exist_ok=True)
r=json.load(open(D/'receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
q=np.load(G/'v60PecAbd/source-raw-and-lift.npz');t=np.load(G/'v60PecAbd/component0-exact-tets.npz')
V=q['positionsMm'];F=q['faces'].astype(int);W=t['nodesMm'];E=t['elements'].astype(int);I=t['boundaryIndices'].astype(int);wt=t['restVolume'];weights=q['weights'];pin=q['rawFixed0']|q['rawFixed1']
assert len(V)==3775 and len(F)==7546 and len(E)==14033 and int(pin.sum())==372 and int(q['rawFixed0'].sum())==0
assert np.max(abs(W[I]-V))<1e-8 and len(np.unique(I))==len(V)
P0=I[pin];free=np.setdiff1d(np.arange(len(W)),P0)
def tensor(X):return np.stack([X[E[:,i]]-X[E[:,0]]for i in (1,2,3)],axis=2)
inv=np.linalg.inv(tensor(W));assert np.all(wt>0)
def deform(X):return tensor(X)@inv
B=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=wt[:,None,None]*np.einsum('nik,njk->nij',B,B)
rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
mass=np.zeros(len(W));np.add.at(mass,E.ravel(),np.repeat(wt/4,4))
soft=.015*mass;Hf=splu((K[free][:,free]+diags(np.maximum(soft[free],1e-8))).tocsc());Kp=K[free][:,P0]
qH=fr['prep']['bones']['humerus'];rot=Slerp([0,1],Rotation.from_quat([[0,0,0,1],qH['q']]));p0=np.array(qH['rest'])/s;p1=np.array(qH['p'])/s
def rig(a):return rot([a])[0],p0+a*(p1-p0)
def pinTarget(a):
 Q,p=rig(a);return Q.apply(W[P0]-p0)+p
def qmul(a,b):
 a=np.asarray(a);b=np.asarray(b);v=np.cross(a[...,:3],b[...,:3])+a[...,:3]*b[...,3,None]+b[...,:3]*a[...,3,None];w=a[...,3]*b[...,3]-(a[...,:3]*b[...,:3]).sum(-1);return np.concatenate((v,w[...,None]),axis=-1)
def target(a):
 Q,p=rig(a);qr=Q.as_quat();qr=qr if qr[3]>=0 else -qr;tr=p-Q.apply(p0);dual=.5*qmul(np.r_[tr,0.],qr)
 w=weights**2;q=(1-w[:,None])*np.array([0,0,0,1])+w[:,None]*qr;d=w[:,None]*dual;n=np.linalg.norm(q,axis=1);q/=n[:,None];d/=n[:,None];c=q.copy();c[:,:3]*=-1
 X=W.copy();X[I]=Rotation.from_quat(q).apply(V)+2*qmul(d,c)[:,:3];X[P0]=pinTarget(a);return X
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
AT=P('/workspace/scratch/b4651699ace7/user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
d={'name':'originalPecAbd','V':V,'F':F,'vid':I,'pin':pin};shape=SurfaceShapeBarrier(d)
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
obstacles=[]
for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:obstacles.append(BoneObstacle(d,Bone(fn,fr['prep']['bones'][k]),fr['prep']['bones'][k],k))
manifest=json.loads((R/'bone-manifest.json').read_text())
for e in manifest:
 if e['id'] not in ([f'R{i}'for i in range(3,10)]+[f'cartR{i}'for i in range(3,8)]+['sternalBody','xiphoid','manubrium']):continue
 obstacles.append(BoneObstacle(d,Bone(e['file'],identity),identity,e['id']))
def load(x,dt='<f4'):
 b=(D/x['path']).read_bytes();assert H(b)==x['sha'];return np.frombuffer(b,dt).copy()
neighbors=[]
for row in fr['pose']['targetRows']:
 if row['id']=='v60PecAbd':continue
 B0=load(row['rest']).reshape(-1,3).astype(float)/s;B1=load(row['positions']).reshape(-1,3).astype(float)/s;BF=load(row['faces'],'<u4').reshape(-1,3).astype(int)
 # Actual neighboring surfaces, interpolated only for the numerical construction.
 d['Y']=target(1)[I];neighbors.append(FixedSurfaceSupport(d,B0,B1,BF,row['id'],enumerate_pairs,sat))
mu=1.;bulk=100.;bandLam=150.;pre=np.sqrt(np.maximum(K.diagonal()[free]*(mu+(bulk+bandLam)*.06)+soft[free]+mass[free]*20,1e-6))
def metrics(X,a):
 J=np.linalg.det(deform(X));A=X[I][F];Ar=np.linalg.norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]),axis=1)/2/shape.a0;ER=np.linalg.norm(X[shape.E[:,1]]-X[shape.E[:,0]],axis=1)/shape.len0
 return {'a':a,'nonpositive':int((J<=0).sum()),'minJ':float(J.min()),'maxJ':float(J.max()),'bandOut':int(((J<.5)|(J>2)).sum()),'bandOutVolumeFrac':float(wt[(J<.5)|(J>2)].sum()/wt.sum()),'totalVolumeRatio':float(wt@J/wt.sum()),'areaBad':int(((Ar<.5)|(Ar>2)).sum()),'edgeBad':int(((ER<.5)|(ER>2)).sum()),'pinErrorMm':float(np.max(np.linalg.norm(X[P0]-pinTarget(a),axis=1)))}
def checkpoint(X,a,phase,logs):
 np.savez_compressed(O/'checkpoint.npz',nodesMm=X,elements=E,sourceBoundaryIndices=I,phase=phase,a=a)
 (O/'progress.json').write_text(json.dumps({'scope':__doc__,'rows':logs,'checkpointSHA':H((O/'checkpoint.npz').read_bytes()),'releaseReady':False},indent=2))
# Exact same incomplete static point; no advance to a new parameter.
cp=np.load('/tmp/v077-1030/pecvol/checkpoint.npz');mc=np.load('/tmp/v077-1030/pecvol-margin-diagnostic.npz')
X0=cp['nodesMm'].copy();Xm=mc['nodesMm'].copy();a=float(cp['a']);assert np.array_equal(cp['elements'],E) and np.array_equal(mc['elements'],E)
assert np.array_equal(X0[P0],pinTarget(a)) and np.array_equal(Xm[P0],X0[P0])
assert np.linalg.det(deform(X0)).min()>EPS and np.linalg.det(deform(Xm)).min()>EPS
def inspect(X):
 m=metrics(X,a)
 m['bones']=[b.measure(X,a) for b in obstacles];h,u,_=enumerate_pairs(X[I][F],X[I][F],F,F,True);m['self']={'actual':len(h),'unresolved':len(u)}
 sets={'self':(h,u)}
 for n in neighbors:
  h,u,_=n.oracle(X[I][F],n.pose(a)[n.G]);m.setdefault('neighbors',[]).append({'name':n.name,'actual':len(h),'newRest':len(h-n.r),'unresolved':len(u),'sourcePairs':len(n.r)});sets[n.name]=(h-n.r,u-n.ru)
 return m,sets
def relative(m,sets,base,baseSets):
 compare={'positive':m['nonpositive']==0 and m['minJ']>EPS,'pinExact':m['pinErrorMm']<1e-10,'shapeCountNoWorse':m['areaBad']<=base['areaBad'] and m['edgeBad']<=base['edgeBad'],'volumeCountNoWorse':m['bandOut']<=base['bandOut'] and m['bandOutVolumeFrac']<=base['bandOutVolumeFrac']+1e-12,'boneNoNew':all(x['newDepthOver.1']<=y['newDepthOver.1'] and x['maxAdditionalMm']<=max(.1,y['maxAdditionalMm'])+1e-10 for x,y in zip(m['bones'],base['bones']))}
 rel={}
 for k,(h,u) in sets.items():
  h0,u0=baseSets[k];rel[k]={'new':len(h-h0),'removed':len(h0-h),'unresolvedNew':len(u-u0),'count':len(h),'before':len(h0)}
 compare['noNewPair']=all(v['new']==0 and v['unresolvedNew']==0 for v in rel.values());compare['allCountsNoWorse']=all(v['count']<=v['before']for v in rel.values());compare['strictContactImprovement']=sum(v['count']for v in rel.values())<sum(v['before']for v in rel.values())
 return {'checks':compare,'pairs':rel,'researchImprovement':all(compare.values())}
baseM,baseS=inspect(X0);marginM,marginS=inspect(Xm);mb=relative(marginM,marginS,baseM,baseS)
print('FIXED_BASE',json.dumps(baseM),flush=True);print('MARGIN_GEOMETRY',json.dumps({'m':marginM,'relative':mb}),flush=True)
# Margin is used only if it does not create new/worse source-relative contacts
# and nonworsening shape/volume counts. It is not a physical-angle state.
validMargin=all(mb['checks'][k] for k in ('positive','pinExact','shapeCountNoWorse','volumeCountNoWorse','boneNoNew','noNewPair','allCountsNoWorse'))
qbest=np.load('/tmp/v077-1100/abd-fixed-margin-lp/lp-diagnostic-improved.npz');assert np.array_equal(E,qbest['elements']) and np.array_equal(I,qbest['sourceBoundaryIndices']) and float(qbest['a'])==a;Xstart=qbest['nodesMm'];assert np.array_equal(Xstart[P0],X0[P0]);startM,startS=inspect(Xstart)
results=[];best=None
# Explicit feasible linearized correction: preserve every currently disjoint nearby
# triangle pair using its CURRENT separating axis, target only original-source
# new intersecting pairs. Positive numeric path and exact contact filter are separate.
from scipy.optimize import linprog
from fixed_neighbor_support1030 import near_pairs,axes_all
from scipy.sparse import coo_matrix
var=np.full(len(W),-1,int);var[free]=np.arange(len(free))
def lp_trial(base,trust):
 Crows=[];Ccols=[];Cvals=[];rhs=[];rowCount=0;nextZ=3*len(free);zcost=[];zbounds=[];stats=[]
 # append a set of rows with per-node 3-coordinate coefficients
 def append(ids,coeff,bb,slack=None):
  nonlocal rowCount
  ids=np.asarray(ids,int);coeff=np.asarray(coeff,float);bb=np.asarray(bb,float);n=len(bb)
  assert ids.shape[:2]==coeff.shape[:2] and coeff.shape==(n,ids.shape[1],3)
  vv=var[ids];use=vv>=0
  for dim in range(3):
   rr,cc=np.nonzero(use);Crows.extend((rowCount+rr).tolist());Ccols.extend((3*vv[rr,cc]+dim).tolist());Cvals.extend(coeff[rr,cc,dim].tolist())
  if slack is not None:
   si=np.asarray(slack,int);q=np.flatnonzero(si>=0);Crows.extend((rowCount+q).tolist());Ccols.extend(si[q].tolist());Cvals.extend(np.ones(len(q)).tolist())
  # The zero update is a feasible baseline; tiny signed arithmetic residue is harmless.
  if len(bb) and bb.min()<-1e-7:raise ValueError(('nonfeasible baseline row',float(bb.min())))
  rhs.extend(np.maximum(bb,0.).tolist());rowCount+=n
 # Triangles within a conservative distance bound of all possible vertex updates.
 # Any two moving points have displacement <=2*sqrt(3)*trust.
 margin=2*np.sqrt(3)*trust+.01
 XA=base[I][F]
 def pair_rows(B0,B1,G,otherIds,name,self_,sourcePairs):
  nonlocal nextZ
  YA=B1[G]
  candidates=sorted(near_pairs(XA,YA,sat,margin))
  if self_:candidates=[(i,j)for i,j in candidates if i<j and not np.intersect1d(F[i],F[j]).size]
  hits,unc,_=enumerate_pairs(XA,YA,F if self_ else None,G if self_ else None,self_)
  targets=hits-sourcePairs;raw2=len(candidates);countProtected=0;countTarget=0;oldNoAxis=0
  for st in range(0,len(candidates),2000):
   u=candidates[st:st+2000];ij=np.asarray(u,int);ia,ib=ij.T;A1=XA[ia];B1p=YA[ib]
   gap,norms=sat(A1,B1p);target=np.array([k in targets for k in u])
   # If an actual target crossing has an axis separating the source geometry,
   # select the best such source-oriented axis; for existing separated pairs
   # use actual current separating axes to guarantee no new intersections.
   if target.any():
    j=np.flatnonzero(target);A0=V[F[ia[j]]];B0p=B0[G[ib[j]]]
    d0,ns=axes_all(A0,B0p);ncur=norms[j,None,:]
    pa=np.einsum('nvi,nki->nkv',A0,ncur);pb=np.einsum('nvi,nki->nkv',B0p,ncur);gp=pa.min(2)-pb.max(2);gn=pb.min(2)-pa.max(2);ncur=ncur*np.where(gp>=gn,1.,-1.)[:,:,None];curValid=np.maximum(gp,gn)>1e-7
    alln=np.concatenate([ns,ncur],axis=1);valid=np.concatenate([d0>1e-7,curValid],axis=1)
    ag=np.einsum('nvi,nki->nkv',A1[j],alln);bg=np.einsum('nvi,nki->nkv',B1p[j],alln);gcur=ag.min(2)-bg.max(2)
    valid&=np.linalg.norm(alln,axis=2)>.999
    gcur[~valid]=-np.inf;chooser=gcur.argmax(1);ok=valid.any(1)
    oldNoAxis+=int((~ok).sum());norms[j[ok]]=alln[np.flatnonzero(ok),chooser[ok]]
    target[j[~ok]]=False
   za=np.einsum('nvi,ni->nv',A1,norms);zb=np.einsum('nvi,ni->nv',B1p,norms);sep=za.min(1)-zb.max(1)
   # Do not force originally overlapping source pairs that remain intersecting.
   skip=np.array([k in hits and k in sourcePairs for k in u]);keep=~skip
   # An uncertain pair gets a no-deterioration support even if SAT gap is tiny/negative.
   Aids=I[F[ia]];Bids=otherIds[G[ib]] if self_ else np.broadcast_to(P0[0],Aids.shape)
   for j in np.flatnonzero(keep):
    minSep=sep[j] if target[j] or sep[j]<.0005 else .0005
    zid=-1
    if target[j] and sep[j]<.0005:
     zid=nextZ;nextZ+=1;zcost.append(-1.);zbounds.append((0.,max(.0005-sep[j],0.)));countTarget+=1
    else:countProtected+=1
    # All nine pair inequalities enforce the complete triangle support gap.
    ids=[];coeff=[];bb=[]
    for k in range(3):
     for l in range(3):
      ids.append([Aids[j,k],Bids[j,l]]);coeff.append([-norms[j],norms[j] if self_ else np.zeros(3)]);bb.append(za[j,k]-zb[j,l]-minSep)
    append(ids,coeff,bb,np.full(9,zid))
  stats.append({'group':name,'nearPairs':raw2,'actualHits':len(hits),'sourceRelativeTargets':len(targets),'protectedRowsPairs':countProtected,'targetedPairs':countTarget,'noSourceAxis':oldNoAxis,'unresolved':len(unc)})
 # actual source-rest self intersections preserved apart (source abdomen has none).
 h0,u0,_=enumerate_pairs(V[F],V[F],F,F,True)
 pair_rows(V,base[I],F,I,'self',True,h0)
 for n in neighbors:pair_rows(n.B0,n.pose(a),n.G,None,n.name,False,n.r)
 # Bone sample support constraints, no additional source-depth worsening beyond
 # the same 0.1 mm criterion. Protect existing earlier depth.
 for b in obstacles:
  b.normals={};b.lam={};b.refresh(base,a,margin+.3)
  if b.active is None:continue
  ids,bary,nn,bias,w,lm,sel=b.active;Q=np.einsum('nvi,nv->ni',base[ids],bary);gap=bias-np.einsum('ni,ni->n',nn,Q);lim=np.maximum(gap,.07)
  append(ids,-bary[:,:,None]*nn[:,None,:],lim-gap)
 # Linearized material shape and volume bounds: preserve all originally good
 # elements/faces/edges, do not worsen the direction of existing band outliers.
 def band(ids,coeff,value,lower,upper):
  lo=np.minimum(lower,value);hi=np.maximum(upper,value)
  append(ids,coeff,hi-value);append(ids,-coeff,value-lo)
 edges=shape.E;e=base[edges[:,1]]-base[edges[:,0]];ln=norm(e);unit=e/np.maximum(ln,1e-30)[:,None];band(edges,np.stack([-unit,unit],axis=1),ln,.5*shape.len0,2*shape.len0)
 A=base[shape.F];u=A[:,1]-A[:,0];v0=A[:,2]-A[:,0];cr=np.cross(u,v0);cl=norm(cr);n=cr/np.maximum(cl,1e-30)[:,None];c1=.5*np.cross(v0,n);c2=.5*np.cross(n,u);c0=-c1-c2;band(shape.F,np.stack([c0,c1,c2],axis=1),cl/2,.5*shape.a0,2*shape.a0)
 H=deform(base);J=np.linalg.det(H);C=np.stack([np.cross(H[:,:,1],H[:,:,2]),np.cross(H[:,:,2],H[:,:,0]),np.cross(H[:,:,0],H[:,:,1])],axis=2);gJ=np.einsum('tij,tkj->tki',C,B);band(E,gJ,J,np.full(len(J),.5),np.full(len(J),2.));append(E,-gJ,J-.075)
 # L1 minimum movement to discourage arbitrary changes in unconstrained regions.
 nd=3*len(free);na=nextZ;nn=nd+len(zcost)+nd
 for sign in (1.,-1.):
  rr=np.arange(rowCount,rowCount+nd);Crows.extend(rr.tolist());Ccols.extend(np.arange(nd).tolist());Cvals.extend(np.full(nd,sign).tolist())
  Crows.extend(rr.tolist());Ccols.extend((na+np.arange(nd)).tolist());Cvals.extend((-np.ones(nd)).tolist());rhs.extend(np.zeros(nd).tolist());rowCount+=nd
 matrix=coo_matrix((np.array(Cvals,float),(np.array(Crows,np.int32),np.array(Ccols,np.int32))),shape=(rowCount,nn)).tocsr()
 obj=np.r_[np.zeros(nd),zcost,np.full(nd,.015)];bounds=[(-trust,trust)]*nd+zbounds+[(0.,trust)]*nd
 print('LP_SETUP',json.dumps({'trustMm':trust,'rows':rowCount,'cols':nn,'nonzero':matrix.nnz,'pairs':stats}),flush=True)
 res=linprog(obj,A_ub=matrix,b_ub=np.asarray(rhs,float),bounds=bounds,method='highs',options={'time_limit':140})
 report={'trust':trust,'status':int(res.status),'message':res.message,'success':bool(res.success),'stats':stats,'rows':rowCount,'cols':nn,'nonzero':matrix.nnz,'trials':[]}
 if res.x is None:return report,None
 Z=base.copy();Z[free]+=res.x[:nd].reshape(-1,3);Z[P0]=base[P0];report['objective']=float(res.fun);report['maxMovementMm']=float(norm(Z-base).max());report['maxConstraintViolation']=float(np.maximum(matrix@res.x-np.asarray(rhs),0).max())
 best=None
 for fraction in [1.,.5,.25,.125]:
  cc=determinant_coefficients(deform(base),deform(Z-base));cert=positive_segment(cc,fraction)
  if not cert:report['trials'].append({'fraction':fraction,'certified':False});continue
  Y=base+fraction*(Z-base);Y[P0]=base[P0];m,sets=inspect(Y);cmp=relative(m,sets,startM,startS)
  row={'fraction':fraction,'certified':True,'m':m,'relative':cmp};report['trials'].append(row)
  print('LP_FILTER',json.dumps({'trust':trust,**row}),flush=True)
  if cmp['researchImprovement'] and m['minJ']>=.065:
   score=sum(v['count']for v in cmp['pairs'].values())
   if best is None or score<best[0]:best=(score,Y.copy(),fraction)
 return report,best
reports=[];best=None
# Small trust box first. Exact geometry filter protects actual, not only linearized, contact.
for trust in [.025,.06,.10]:
 report,x=lp_trial(Xstart.copy(),trust);reports.append(report);print('LP_RESULT',json.dumps({k:v for k,v in report.items()if k!='trials'}),flush=True)
 if x and (best is None or x[0]<best[0]):best=(x[0],x[1],trust,x[2])
 out={'scope':'Fixed static parameter with explicit nearby currently separated triangle support constraints, material/shape linearization, bone samples and exact filter. Not physical motion.', 'a':a,'marginUsed':validMargin,'start':startM,'trials':reports,'releaseReady':False}
 if best:
  np.savez_compressed(O/'lp-diagnostic-improved.npz',nodesMm=best[1],elements=E,sourceBoundaryIndices=I,a=a);out['best']={'score':best[0],'trust':best[2],'fraction':best[3],'sha':H((O/'lp-diagnostic-improved.npz').read_bytes()),'acceptedGeometry':False}
 (O/'lp-receipt.json').write_text(json.dumps(out,indent=2))
print('LP_DONE',json.dumps({'best':out.get('best')}),flush=True)
