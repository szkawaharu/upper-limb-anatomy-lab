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
R=P('research');D=P('/tmp/gap1030');D=next(f.parent for f in D.rglob('receipt.json'));G=P('/tmp/pecraw1030');G=next(f.parent for f in G.rglob('receipt.json'));O=P('test-results/v077-pec-abd-volume-1030');O.mkdir(parents=True,exist_ok=True)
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
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
d={'name':'originalPecAbd','V':V,'F':F,'vid':I,'pin':pin};shape=SurfaceShapeBarrier(d)
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
obstacles=[]
for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:obstacles.append(BoneObstacle(d,Bone(fn,fr['prep']['bones'][k]),fr['prep']['bones'][k],k))
html=P('index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1))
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
logs=[];cur=0.;step=.025;X=W.copy();t0=time.monotonic()
while cur<1-1e-12:
 a=min(1.,cur+step);pg=pinTarget(a);pred=X.copy();dp=pg-X[P0];pred[free]+=Hf.solve(-Kp@dp);pred[P0]=pg
 coeff=determinant_coefficients(deform(X),deform(pred-X))
 if not positive_segment(coeff,1.):
  print('PEC_PREDICT_REJECT',cur,a,flush=True);step*=.5
  if step<.001:checkpoint(X,cur,'stopped-positive',logs);raise ValueError('no certified continuation, preserve previous static point')
  continue
 X=run(pred,a,400.,45,logs);cur=a;step=min(.125,step*1.3)
 if time.monotonic()-t0>780:raise TimeoutError('static solve time limit, saved positive checkpoint')
for k in [800.,1600.]:X=run(X,1.,k,80,logs)
out=(X[I]*s).astype('<f4');outFile=O/'abd-source-candidate.f32';outFile.write_bytes(out.tobytes())
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':logs,'final':metrics(X,1.),'candidateSHA':H(outFile.read_bytes()),'releaseReady':False},indent=2))
