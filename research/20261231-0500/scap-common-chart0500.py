"""One common smooth spatial anchor chart for five meshes, fitted to
unchanged original source weights and soft source-near-scapula guidance.
Exact 0/1 owner identities retained. Compare linear/rotational/screw
interpolation and sampled Jacobian determinant; no claim of globally
injective or volume-certified map. Research alternatives only."""
from pathlib import Path
import numpy as np,json,itertools,gzip,hashlib
from scipy.optimize import minimize,LinearConstraint
from scipy.spatial.transform import Rotation
D=Path('work0330');R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0500/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];mt=json.load(open(O/'high-motion-audit0500.json'));xs=[];ws=[];fs=[];es=[];ls=[];ars=[];regions=[];ti=[];start=0
for k in keys:
 x=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4').astype(float);f=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);e=np.unique(np.sort(f[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);l=N(x[e[:,1]]-x[e[:,0]]);ar=N(np.cross(x[f[:,1]]-x[f[:,0]],x[f[:,2]]-x[f[:,0]]));xs.append(x);ws.append(w);fs.append(f);es.append(e);ls.append(l);ars.append(ar);regions.append(slice(start,start+len(x)));ti.append(np.array(mt['softSourceScapulaTargetIDs'][k],int));start+=len(x)
X=np.concatenate(xs);w=np.concatenate(ws);start=0;soft=[]
for x,ii in zip(xs,ti):soft.extend((start+ii).tolist());start+=len(x)
soft=np.array(soft,int);pin=(w==0)|(w==1);soft=soft[~pin[soft]];ctr=X.mean(0);scale=X.std(0);z=(X-ctr)/scale;weights=np.concatenate([np.full(len(x),1/(len(x)*5))for x in xs]);weights[soft]*=2;weights/=weights.sum()
rig0=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rigs={a:next(q['bones']['scapula']for q in rig0['stockFrames']if q['angle']==a and q['yaw']==315)for a in (30,60,90,135)}
def smoothclip(v,eps=.015):
 t=np.clip(v,0,1);dv=((v>0)&(v<1)).astype(float)
 for upper in (False,True):
  a=1-v if upper else v;m=(a>0)&(a<eps);u=a[m]/eps;val=eps*(6*u**3-8*u**4+3*u**5);slope=18*u**2-32*u**3+15*u**4;t[m]=1-val if upper else val;dv[m]=slope
 return t,dv
def evalmat(z,terms):
 p=np.stack([z**i for i in range(7)],axis=2);A=np.ones((len(z),len(terms)))
 for j in range(3):A*=p[:,j,terms[:,j]]
 G=[]
 for j in range(3):
  B=np.ones_like(A)
  for l in range(3):B*=p[:,l,np.maximum(terms[:,l]-(l==j),0)]
  G.append(B*terms[:,j][None,:]/scale[j])
 return A,G
def fit(degree,regScale,softFloor):
 terms=np.array([q for q in itertools.product(range(degree+1),repeat=3)if sum(q)<=degree]);A,G=evalmat(z,terms);reg=regScale*np.maximum(terms.sum(1),1)**4;init=np.linalg.lstsq(A*np.sqrt(weights[:,None]),w*np.sqrt(weights),rcond=None)[0]
 def fun(c):
  raw=A@c;t,grad=smoothclip(raw);e=t-w;return np.sum(weights*e*e)+np.sum(reg*c*c),2*(A.T@(weights*e*grad))+2*reg*c
 lo=np.where(w[pin]==0,-np.inf,1.000001);hi=np.where(w[pin]==0,-.000001,np.inf);C=np.r_[A[pin],A[soft]];low=np.r_[lo,softFloor*w[soft]];high=np.r_[hi,np.full(len(soft),np.inf)]
 sol=minimize(fun,init,jac=True,constraints=[LinearConstraint(C,low,high)],method='SLSQP',options={'maxiter':220,'ftol':1e-10});raw=A@sol.x;t,fac=smoothclip(raw);pinerr=float(np.abs(t[pin]-w[pin]).max(initial=0));targeterr=float(np.maximum(softFloor*w[soft]-t[soft],0).max(initial=0));grad=np.stack([B@sol.x for B in G],axis=1)*fac[:,None];fitrow={'degree':degree,'reg':regScale,'softFloor':softFloor,'success':bool(sol.success),'message':str(sol.message),'pinError':pinerr,'softFloorMaxViolation':targeterr,'rmse':float(np.sqrt(np.mean((t-w)**2))),'newClamp0':int(((w!=0)&(t==0)).sum()),'newClamp1':int(((w!=1)&(t==1)).sum()),'params':sol.x.tolist(),'terms':terms.tolist(),'centerMm':ctr.tolist(),'scaleMm':scale.tolist()};return t,grad,fitrow
def mappts(t,grad,a,mode):
 b=rigs[a];rot=Rotation.from_quat(b['q']);r0=np.array(b['rest'])/S;p=np.array(b['p'])/S;om=rot.as_rotvec();d=p-r0;V=rot.apply(X-r0)+p
 if mode=='linear':
  Y=X+t[:,None]*(V-X);A=(1-t[:,None,None])*np.eye(3)+t[:,None,None]*rot.as_matrix();J=A+(V-X)[:,:,None]*grad[:,None,:]
 elif mode=='rot':
  R=Rotation.from_rotvec(t[:,None]*om);v=R.apply(X-r0);Y=v+r0+t[:,None]*d;der=np.cross(om,v)+d;J=R.as_matrix()+der[:,:,None]*grad[:,None,:]
 else:
  # Rigid SE(3) screw interpolation, using the left Jacobian of SO(3).
  theta=N(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]])
  K2=K@K;V1=np.eye(3)+(1-np.cos(theta))/theta**2*K+(theta-np.sin(theta))/theta**3*K2;vel=np.linalg.solve(V1,d);R=Rotation.from_rotvec(t[:,None]*om);ta=t[:,None,None];tv=(ta*np.eye(3)+(1-np.cos(theta*ta))/theta**2*K+(theta*ta-np.sin(theta*ta))/theta**3*K2)@vel;Y=R.apply(X-r0)+r0+tv;der=np.cross(om,Y-r0)+vel;J=R.as_matrix()+der[:,:,None]*grad[:,None,:]
 return Y,np.linalg.det(J)
def calc(Y,det,a,tag=None):
 rows=[];total=0
 # All stock output exact endpoints at the same verified original geometry.
 for k,x,w,e,f,l,aa,s,ii in zip(keys,xs,ws,es,fs,ls,ars,regions,ti):
  Y1=(Y[s]*S).astype('<f4');root=R.parent if a==135 else Path('/tmp/stock-trap0330');ref=np.fromfile(root/f'{k}-{a}.f32','<f4').reshape(-1,3);pin=(w==0)|(w==1);err=N(Y1[pin].astype(float)-ref[pin].astype(float))/S
  if err.max(initial=0)>.001:raise ValueError('pin')
  Y1[pin]=ref[pin];y=Y1.astype(float)/S;er=N(y[e[:,1]]-y[e[:,0]])/l;ar=N(np.cross(y[f[:,1]]-y[f[:,0]],y[f[:,2]]-y[f[:,0]]))/aa;en=np.maximum(.5-er,0)+np.maximum(er-2,0);an=np.maximum(.5-ar,0)+np.maximum(ar-2,0);total+=float(en.sum()+an.sum());om=rigs[a];rigid=Rotation.from_quat(om['q']).apply(x-np.array(om['rest'])/S)+np.array(om['p'])/S;exp=(1-w[:,None])*x+w[:,None]*rigid;mov=N(y[ii]-x[ii]);tar=N(exp[ii]-x[ii]);rel=np.divide(mov,tar,out=np.zeros_like(mov),where=tar>.01);de=det[s]
  q={'muscle':k,'edgeBad':int((en>0).sum()),'areaBad':int((an>0).sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'loss':float(en.sum()+an.sum()),'pinErrorBeforeExactMm':float(err.max(initial=0)),'movingVertices':int((N(y-x)>.01).sum()),'nearStationary':int((mov<.01).sum()),'nearMoveMedianRatio':float(np.median(rel)),'nearWeightedTargetMedianErrorMm':float(np.median(N(y[ii]-exp[ii]))),'sampledDetRange':[float(de.min()),float(de.max())],'sampledDetOutsidePoint5to2':int(((de<.5)|(de>2)).sum()),'sampledNonPositiveDet':int((de<=0).sum()),'sha':H(Y1.tobytes())};rows.append(q)
  if tag:Y1.tofile(O/f'{k}-{tag}-{a}.f32')
 return total,rows
fits=[];rows=[]
for degree in (2,3,4,5):
 for reg in (1e-6,1e-5):
  t,grad,q=fit(degree,reg,.65);fits.append(q);print('FIT',degree,reg,q['success'],q['pinError'],q['softFloorMaxViolation'],round(q['rmse'],4),flush=True)
  if q['pinError']>1e-8 or q['softFloorMaxViolation']>.002:continue
  for a in (30,60,90,135):
   for mode in ('linear','rot','screw'):
    try:Y,det=mappts(t,grad,a,mode);loss,r=calc(Y,det,a)
    except ValueError:continue
    name=f'chart{degree}-{reg:g}-{mode}';o={'tag':name,'degree':degree,'reg':reg,'angle':a,'mode':mode,'loss':loss,'shapeBad':sum(q['edgeBad']+q['areaBad']for q in r),'detBad':sum(q['sampledDetOutsidePoint5to2']for q in r),'nonpositive':sum(q['sampledNonPositiveDet']for q in r),'nearStationary':sum(q['nearStationary']for q in r),'rows':r};rows.append(o);print(name,a,o['shapeBad'],round(loss,2),'detbad',o['detBad'],'nonpos',o['nonpositive'],'stationary',o['nearStationary'],flush=True)
  (O/'scap-common-chart0500.json').write_text(json.dumps({'scope':__doc__,'fits':fits,'rows':rows,'releaseReady':False},indent=2))
# Retain best high candidate separately for shape and determinant, no conflation.
high=[q for q in rows if q['angle']==135];chosen=[]
if high:
 for q in (min(high,key=lambda q:(q['nearStationary'],q['shapeBad'],q['loss'])),min(high,key=lambda q:(q['nearStationary'],q['nonpositive'],q['detBad'],q['shapeBad']))):
  if q['tag']not in [a['tag']for a in chosen]:chosen.append(q)
for q in chosen:
 f0=next(z for z in fits if z['degree']==q['degree']and z['reg']==q['reg']);terms=np.array(f0['terms']);A,G=evalmat(z,terms);c=np.array(f0['params']);t,fac=smoothclip(A@c);grad=np.stack([g@c for g in G],axis=1)*fac[:,None];Y,det=mappts(t,grad,135,q['mode']);calc(Y,det,135,q['tag'])
(O/'scap-common-chart0500.json').write_text(json.dumps({'scope':__doc__,'fits':fits,'rows':rows,'chosen':chosen,'releaseReady':False},indent=2))
