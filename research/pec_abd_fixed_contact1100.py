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
R=P('/tmp/v077-1100/modules');D=P('/tmp/v077-1030/gap');G=P('/tmp/v077-1030/pec');O=P('/tmp/v077-1100/abd-fixed');O.mkdir(parents=True,exist_ok=True)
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
Xstart=Xm if validMargin else X0;startM,startS=inspect(Xstart)
results=[];best=None
def run_trial(base,kc,boost,it):
 T=target(a)
 for b in obstacles:b.normals={};b.lam={};b.refresh(base,a,.4)
 for n in neighbors:
  n.planes={};n.lam={};n.refresh(base,a,.3)
  if n.active is not None:
   ids,Bpos,nn,w,lm,keys=n.active;h,u,_=n.oracle(base[I][F],n.pose(a)[n.G]);actual=h-n.r
   weight=w*np.array([boost if key in actual else 1. for key in keys])
   n.active=(ids,Bpos,nn,weight,lm,keys)
  # retain every source-separation support; only change contact weighting of currently intersecting pairs.
 def fun(u):
  Y=base.copy();Y[free]+=u.reshape(-1,3)/pre[:,None];A=deform(Y);J=np.linalg.det(A);assert (J>EPS).all()
  l=np.log(J);z=np.maximum(l-np.log(1.05),0)-np.maximum(np.log(.95)-l,0);v=-mu*l+bulk*.5*l*l+bandLam*.5*z*z;dphi=(-mu+bulk*l+bandLam*z)/J;err=Y-T
  val=float(np.sum(wt*(mu*.5*((A*A).sum((1,2))-3)+v))+.5*np.sum(soft*norm(err)**2))
  C=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2);P=mu*A+dphi[:,None,None]*C;g=np.zeros_like(W);tmp=np.einsum('tij,tkj->tki',P,B)*wt[:,None,None];np.add.at(g,E.ravel(),tmp.reshape(-1,3));g+=soft[:,None]*err
  for b in obstacles:val+=b.energy_grad(Y,g,kc)
  for n in neighbors:val+=n.energy_grad(Y,g,kc)
  val+=shape.energy_grad(Y,g,20.,20.)
  return val,(g[free]/pre[:,None]).ravel()
 u=np.zeros(len(free)*3);v=np.random.default_rng(1100).normal(size=u.shape);v/=norm(v);h=1e-6;f,g=fun(u);fd=(fun(u+h*v)[0]-fun(u-h*v)[0])/(2*h);assert abs(fd-g@v)<.005*max(1,abs(fd)),(fd,float(g@v))
 res=optimize_guarded(fun,base,free,pre,deform,maxiter=it,gtol=1e-5);Y=base.copy();Y[free]+=res.x.reshape(-1,3)/pre[:,None];assert np.array_equal(Y[P0],base[P0])
 rec={'kc':kc,'boost':boost,'iterations':res.nit,'maxMovementMm':float(norm(Y-base).max()),'pathMinJ':res.minAcceptedDet,'gradInf':float(np.max(abs(res.jac))),'fractions':[]}
 for t in [.125,.25,.5,1.]:
  if not positive_segment(determinant_coefficients(deform(base),deform(Y-base)),t):rec['fractions'].append({'fraction':t,'certifiedStraightBlend':False});continue
  Z=base+t*(Y-base);Z[P0]=base[P0];m,sets=inspect(Z);cmp=relative(m,sets,startM,startS);rr={'fraction':t,'certifiedStraightBlend':True,'m':m,'relative':cmp};rec['fractions'].append(rr)
  if cmp['researchImprovement']:
   score=sum(v['count'] for v in cmp['pairs'].values())
   global best
   if best is None or score<best[0]:best=(score,Z.copy(),kc,boost,t)
  print('FIXED_CORRECTOR',json.dumps({'kc':kc,'boost':boost,**rr}),flush=True)
 return rec
for k,boost in [(400,2),(800,5),(1600,8),(3200,12)]:
 results.append(run_trial(Xstart.copy(),k,boost,70))
 receipt={'scope':'Same incomplete static parameter; preserve pins/positive path, exact self and three neighbor checks, dense 18-bone samples. Not physical motion.', 'a':a,'baseline':baseM,'margin':marginM,'marginRelative':mb,'marginUsed':validMargin,'start':startM,'trials':results,'releaseReady':False}
 if best is not None:
  np.savez_compressed(O/'diagnostic-improved-checkpoint.npz',nodesMm=best[1],elements=E,sourceBoundaryIndices=I,a=a)
  receipt['best']={'score':best[0],'kc':best[2],'boost':best[3],'fraction':best[4],'sha':H((O/'diagnostic-improved-checkpoint.npz').read_bytes()),'adoptedGeometry':False}
 (O/'receipt.json').write_text(json.dumps(receipt,indent=2))
print('FIXED_DONE',json.dumps({'marginUsed':validMargin,'best':receipt.get('best')}),flush=True)
