"""Derived-rest clavicular pectoralis material continuation, fixed original insertion.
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
R=P('/tmp/v077-1100/modules');D=P('/tmp/v077-1030/gap');G=P('/tmp/v077-1030/pec');O=P('/tmp/v077-1130/clav-continuation');O.mkdir(parents=True,exist_ok=True)
r=json.load(open(D/'receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
q=np.load(G/'v60PecClav/source-raw-and-lift.npz');t=np.load('/tmp/v077-1100/derived-tets/v60PecClav/quality-exact-tets.npz');dr=np.load('/tmp/v077-1100/tet-rest-repair/v60PecClav-derived-rest-candidate.npz')
mi=t['rawMajorIndices'];V=dr['candidateMm'][mi];F=dr['majorFaces'];W=t['nodesMm'];E=t['elements'].astype(int);I=t['boundaryIndices'].astype(int);wt=t['restVolume'];weights=q['weights'][mi];pin=q['rawFixed1'][mi]
assert len(V)==4618 and len(F)==9244 and len(E)==20922 and int(pin.sum())==477 and not q['rawFixed0'][mi].any() and np.array_equal(W[I],V)
P0=I[pin];free=np.setdiff1d(np.arange(len(W)),P0)
def tensor(X):return np.stack([X[E[:,i]]-X[E[:,0]]for i in (1,2,3)],axis=2)
inv=np.linalg.inv(tensor(W));assert np.all(wt>0)
def deform(X):return tensor(X)@inv
B=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=wt[:,None,None]*np.einsum('nik,njk->nij',B,B)
rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
mass=np.zeros(len(W));np.add.at(mass,E.ravel(),np.repeat(wt/4,4))
soft=.08*mass;Hf=splu((K[free][:,free]+diags(np.maximum(soft[free],1e-8))).tocsc());Kp=K[free][:,P0]

qH=fr['prep']['bones']['humerus'];qC=fr['prep']['bones']['clavicle']
def rigid_params(z):
 rot=Slerp([0,1],Rotation.from_quat([[0,0,0,1],z['q']]));p0=np.array(z['rest'])/s;p1=np.array(z['p'])/s
 return rot,p0,p1
def aparam(z,a):
 rot,p0,p1=z;Q=rot([a])[0];return Q, p0+a*(p1-p0)-Q.apply(p0)
rh=rigid_params(qH);rc=rigid_params(qC)
def pinTarget(a):
 Q,p=aparam(rh,a);return Q.apply(W[P0])+p
def qmul(a,b):
 a=np.asarray(a);b=np.asarray(b);v=np.cross(a[...,:3],b[...,:3])+a[...,:3]*b[...,3,None]+b[...,:3]*a[...,3,None];w=a[...,3]*b[...,3]-(a[...,:3]*b[...,:3]).sum(-1);return np.concatenate((v,w[...,None]),axis=-1)
# Extend scalar weights harmonically through quality tetra interior only.
ii=np.setdiff1d(np.arange(len(W)),I);wh=np.zeros(len(W));wh[I]=weights;wh[ii]=splu(K[ii][:,ii].tocsc()).solve(-K[ii][:,I]@weights)
assert wh.min()>=0. and wh.max()<=1.01
def target(a):
 A,pa=aparam(rc,a);B,pb=aparam(rh,a);qa=A.as_quat();qb=B.as_quat();da=.5*qmul(np.r_[pa,0.],qa);db=.5*qmul(np.r_[pb,0.],qb)
 if qa@qb<0:qb=-qb;db=-db
 w=wh**2;q=(1-w[:,None])*qa+w[:,None]*qb;d=(1-w[:,None])*da+w[:,None]*db;n=np.linalg.norm(q,axis=1);q/=n[:,None];d/=n[:,None];c=q.copy();c[:,:3]*=-1
 X=Rotation.from_quat(q).apply(W)+2*qmul(d,c)[:,:3];X[P0]=pinTarget(a);return X
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
AT=P('/workspace/scratch/b4651699ace7/user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
d={'name':'originalPecClav','V':V,'F':F,'vid':I,'pin':pin};shape=SurfaceShapeBarrier(d)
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
 if row['id']=='v60PecClav':continue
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
def run(X,a,kc,it,logs):
 base=X.copy();T=target(a);assert np.array_equal(base[P0],pinTarget(a))
 for b in obstacles:b.refresh(base,a,.4)
 for n in neighbors:n.refresh(base,a,.3)
 def fun(u):
  Y=base.copy();Y[free]+=u.reshape(-1,3)/pre[:,None];A=deform(Y);J=np.linalg.det(A);assert (J>EPS).all()
  l=np.log(J);z=np.maximum(l-np.log(1.05),0)-np.maximum(np.log(.95)-l,0);v=-mu*l+bulk*.5*l*l+bandLam*.5*z*z;dphi=(-mu+bulk*l+bandLam*z)/J;err=Y-T
  val=float(np.sum(wt*(mu*.5*((A*A).sum((1,2))-3)+v))+.5*np.sum(soft*norm(err)**2))
  C=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2);P=mu*A+dphi[:,None,None]*C;g=np.zeros_like(W);tmp=np.einsum('tij,tkj->tki',P,B)*wt[:,None,None];np.add.at(g,E.ravel(),tmp.reshape(-1,3));g+=soft[:,None]*err
  for b in obstacles:val+=b.energy_grad(Y,g,kc)
  for n in neighbors:val+=n.energy_grad(Y,g,kc)
  val+=shape.energy_grad(Y,g,20.,20.)
  return val,(g[free]/pre[:,None]).ravel()
 if not logs:
  u=np.zeros(len(free)*3);v=np.random.default_rng(1030).normal(size=u.shape);v/=np.linalg.norm(v);h=1e-5;f,g=fun(u);fd=(fun(u+h*v)[0]-fun(u-h*v)[0])/(2*h);print('GRAD',fd,float(g@v),flush=True);assert abs(fd-g@v)<.003*max(1,abs(fd))
 res=optimize_guarded(fun,base,free,pre,deform,maxiter=it,gtol=1e-5);Y=base.copy();Y[free]+=res.x.reshape(-1,3)/pre[:,None]
 m=metrics(Y,a);m['energy']=float(res.fun);m['gradInf']=float(np.max(abs(res.jac)));m['iterations']=res.nit;m['certificate']={'minAcceptedDet':res.minAcceptedDet,'checks':res.certificateChecks,'backtracks':res.backtracks,'message':res.message}
 m['bones']=[{**b.measure(Y,a),'AL':b.update_lambda(Y,kc)}for b in obstacles]
 m['neighbors']=[]
 for n in neighbors:
  h,u,_=n.oracle(Y[I][F],n.pose(a)[n.G]);m['neighbors'].append({'name':n.name,'actual':len(h),'newRest':len(h-n.r),'unresolved':len(u),'AL':n.update_lambda(Y,kc)})
 logs.append(m);print('PEC_VOLUME_STEP',json.dumps(m),flush=True);checkpoint(Y,a,'correct',logs)
 return Y

# Independent source-relative checks. Distinguish static numeric continuation
# from the actual physical shoulder angle. No production candidate.
ss=(R/'pec_shared_cone1100.py').read_text();exec(compile(ss[:ss.index('out={}')],'shared','exec'))
def checked(X,a):
 m=metrics(X,a);hh,uu,_=enumerate_pairs(X[I][F],X[I][F],F,F,True);m['selfNonadj']=len(hh);m['selfUncertain']=len(uu);ad=audit(X[I],F);m['selfShared']=sum(len(z.get('hits',[]))for z in ad);m['sharedUncertain']=sum(len(z.get('uncertain',[]))for z in ad)
 m['bones']=[b.measure(X,a)for b in obstacles];m['neighbors']=[]
 for n in neighbors:
  h,u,_=n.oracle(X[I][F],n.pose(a)[n.G]);m['neighbors'].append({'name':n.name,'newRest':len(h-n.r),'unresolved':len(u-n.ru)})
 return m
logs=[];cur=0.;step=.02;X=W.copy();t0=time.monotonic();baseline=checked(X,0.);print('CLAV_BASE',json.dumps(baseline),flush=True)
best={'a':0.,'m':baseline};stages=[]
for it in range(12):
 a=min(.12,cur+step);dp=pinTarget(a)-X[P0];prev=target(cur);tg=target(a);pred=X.copy();pred[free]+=Hf.solve(-Kp@dp+soft[free,None]*(tg[free]-prev[free]));pred[P0]=pinTarget(a)
 coeff=determinant_coefficients(deform(X),deform(pred-X))
 if not positive_segment(coeff,1.):
  print('CLAV_REJECT',cur,a,flush=True);step*=.5
  if step<.0005:break
  continue
 Y=run(pred,a,400.,45,logs);m=checked(Y,a);accepted=m['nonpositive']==0 and m['minJ']>.02 and m['bandOut']==0 and m['areaBad']==0 and m['edgeBad']==0 and m['selfNonadj']==0 and m['selfUncertain']==0 and m['selfShared']==0 and m['sharedUncertain']==0 and all(b['newDepthOver.1']==0 for b in m['bones'])and all(n['newRest']==0 and n['unresolved']==0 for n in m['neighbors'])
 stages.append({'a':a,'passedStrictStatic':accepted,'metrics':m});print('CLAV_CHECK',json.dumps(stages[-1]),flush=True)
 if accepted:
  X=Y;cur=a;step=min(.04,step*1.4);best={'a':a,'m':m};np.savez_compressed(O/'strict-static-checkpoint.npz',nodesMm=X,elements=E,sourceBoundaryIndices=I,a=a,rawMajorIndices=mi)
  if cur>=.12-1e-9:break
 else:
  # retain unmet geometry as a diagnostic only; never advance from it.
  np.savez_compressed(O/'failed-static-diagnostic.npz',nodesMm=Y,elements=E,sourceBoundaryIndices=I,a=a,rawMajorIndices=mi);step*=.5
  if step<.0005:break
 (O/'independent-receipt.json').write_text(json.dumps({'baseline':baseline,'best':best,'stages':stages,'releaseReady':False},indent=2))
 if time.monotonic()-t0>540:break
(O/'independent-receipt.json').write_text(json.dumps({'baseline':baseline,'best':best,'stages':stages,'releaseReady':False},indent=2))
