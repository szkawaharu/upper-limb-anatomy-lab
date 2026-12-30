"""Fit a single common divergence-free ambient velocity field to softly
guide five source muscle meshes toward their original weighted-anchor
trajectories. Base field retains every exact source owner. Additional
compact curl supports remain disjoint from hard owner paths. No new pins;
soft targets are source-weight/proximity hypotheses, not anatomical proof."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,time
from scipy.spatial import cKDTree,ConvexHull
from scipy.spatial.transform import Rotation
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import lsqr
D=Path('work0330');R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0500/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);N1=lambda a:a/N(a);keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];X0=[];W0=[];F0=[];E0=[];LL=[];AA=[];slices=[];ti=[];beg=0;radius=float(sys.argv[1]);spacing=float(sys.argv[2]);reg=float(sys.argv[3]);gain=float(sys.argv[4]);mode=sys.argv[5];steps=int(sys.argv[6]);tag=f'scapfeedback-{mode}-{radius:g}-{spacing:g}-{reg:g}-{gain:g}-{steps}'
mt=json.load(open(O/'high-motion-audit0500.json'));rng=np.random.default_rng(1350500);fitIDs=[];fitW=[]
for k in keys:
 x=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4');f=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);e=np.unique(np.sort(f[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);l=N(x[e[:,1]]-x[e[:,0]]);a=N(np.cross(x[f[:,1]]-x[f[:,0]],x[f[:,2]]-x[f[:,0]]));X0.append(x);W0.append(w);F0.append(f);E0.append(e);LL.append(l);AA.append(a);slices.append(slice(beg,beg+len(x)));ii=np.array(mt['softSourceScapulaTargetIDs'][k],int);ti.append(ii);free=np.flatnonzero((w>0)&(w<1));soft=ii[(w[ii]>0)&(w[ii]<1)];soft=rng.choice(soft,min(len(soft),300),replace=False);rest=np.setdiff1d(free,soft);gen=rng.choice(rest,min(500,len(rest)),replace=False);fitIDs.extend((beg+soft).tolist());fitIDs.extend((beg+gen).tolist());fitW.extend([1.5]*len(soft)+[.65]*len(gen));beg+=len(x)
X=np.concatenate(X0);w=np.concatenate(W0);B=X[w==0];P=X[w==1];c0=P.mean(0);fc=X[(w>0)&(w<1)].mean(0);bc=B.mean(0);Bh=B[ConvexHull(B).vertices];Ph=P[ConvexHull(P).vertices];fitIDs=np.array(fitIDs,int);fitW=np.array(fitW,float)
rig0=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(r['bones']['scapula']for r in rig0['stockFrames']if r['angle']==135 and r['yaw']==315);rot=Rotation.from_quat(rig['q']);om=rot.as_rotvec();c1=rot.apply(c0-np.array(rig['rest'])/S)+np.array(rig['p'])/S;d=c1-c0
def base_params(t):
 rt=Rotation.from_rotvec(t*om);center=c0+t*d;pa=rt.apply(Ph-c0)+center;ax=N1(.5*np.array([1.,0,0])+.5*N1(center-bc));s0=float((Bh@ax).max()+.2);s1=float((pa@ax).min()-.2);assert s1>s0;g=center+rt.apply(.25*(fc-c0));return center,ax,s0,s1,g
def base_vel(Y,p):
 cen,ax,s0,s1,g=p;r=Y-cen;rr=Y-g;z=np.clip((Y@ax-s0)/(s1-s0),0,1);ww=z*z*z*(10-15*z+6*z*z);dw=30*z*z*(1-z)*(1-z)/(s1-s0);rt=rr-(rr@ax)[:,None]*ax;k=np.cross(ax,om);bb=float(ax@(d+np.cross(om,g-cen)));kr=rt@k;L=np.sum(rt*rt,1);grad=.5*bb*rt+(L[:,None]*k+2*kr[:,None]*rt)/8;return ww[:,None]*(d+np.cross(om,r))-dw[:,None]*grad
Bdim=3 if mode=='translation'else 11;M=[]
for i in range(3):
 for j in range(3):
  if i!=j:
   q=np.zeros((3,3));q[i,j]=1;M.append(q)
M.extend([np.diag([1.,-1.,0.])/np.sqrt(2),np.diag([1.,1.,-2.])/np.sqrt(6)]);M=np.array(M)
def weights(V,c,r):
 q=V-c;L=N(q);inner=.15*r;u=np.clip((L-inner)/(r-inner),0,1);ww=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(r-inner);g=np.divide(q,L[:,None],out=np.zeros_like(q),where=L[:,None]>0)*dw[:,None];W=(ww+.5*np.sum(g*q,1))[:,None,None]*np.eye(3)[None]-.5*q[:,:,None]*g[:,None,:]
 if Bdim==3:return W
 v=np.einsum('kij,nj->nki',M,q)/r;pot=-np.cross(q[:,None,:],v)/3;aff=ww[:,None,None]*v+np.cross(g[:,None,:],pot);return np.concatenate([W,aff.transpose(0,2,1)],axis=2)
def basis(V,centers,rad):
 tree=cKDTree(V);rr=[];cc=[];vv=[]
 for j,(c,r)in enumerate(zip(centers,rad)):
  i=np.asarray(tree.query_ball_point(c,r),int)
  if not len(i):continue
  W=weights(V[i],c,r);rr.append(np.broadcast_to(3*i[:,None,None]+np.arange(3)[None,:,None],W.shape).ravel());cc.append(np.broadcast_to(Bdim*j+np.arange(Bdim)[None,None,:],W.shape).ravel());vv.append(W.ravel())
 return csr_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(3*len(V),Bdim*len(centers)))
def local_vel(V,center,rad,coef):
 tree=cKDTree(V);out=np.zeros_like(V)
 for c,r,a in zip(center,rad,coef):
  if N(a)<1e-12:continue
  ii=np.array(tree.query_ball_point(c,r),int)
  if len(ii):out[ii]+=np.einsum('nij,j->ni',weights(V[ii],c,r),a)
 return out
def anchor(t,pts):return Rotation.from_rotvec(t*om).apply(pts-c0)+c0+t*d
# Original source weights chosen as soft guidance, not changed. Direct
# soft target near scapula retains exact original stored weights.
def desired(t,pts,weights):return (1-weights[:,None])*pts+weights[:,None]*anchor(t,pts)
def metric(Y,save=False):
 rows=[];loss=0.;stationary=0;ml=0
 for k,x,w,s,e,f,ll,aa,ii in zip(keys,X0,W0,slices,E0,F0,LL,AA,ti):
  p=(Y[s]*S).astype('<f4');stock=np.fromfile(R.parent/f'{k}-135.f32','<f4').reshape(-1,3);pin=(w==0)|(w==1);pe=N(p[pin].astype(float)-stock[pin].astype(float))/S;assert pe.max(initial=0)<.002,(k,pe.max());p[pin]=stock[pin];v=p.astype(float)/S;er=N(v[e[:,1]]-v[e[:,0]])/ll;ar=N(np.cross(v[f[:,1]]-v[f[:,0]],v[f[:,2]]-v[f[:,0]]))/aa;en=np.maximum(.5-er,0)+np.maximum(er-2,0);an=np.maximum(.5-ar,0)+np.maximum(ar-2,0);loss+=float(en.sum()+an.sum());expect=desired(1,x,w);mov=N(v-x)[ii];exp=N(expect-x)[ii];rel=np.divide(mov,exp,out=np.zeros_like(mov),where=exp>.01);stationary+=int((mov<.01).sum());ml+=float(np.maximum(.75-rel,0).mean());row={'muscle':k,'edgeBad':int((en>0).sum()),'areaBad':int((an>0).sum()),'loss':float(en.sum()+an.sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'pinErrorMm':float(pe.max(initial=0)),'nearCount':len(ii),'nearMoving':int((mov>.01).sum()),'nearMotionMedianMm':float(np.median(mov)),'nearWeightedTargetMotionMedianMm':float(np.median(exp)),'nearMovementRatioMedian':float(np.median(rel)),'nearWeightedTargetErrorMedianMm':float(np.median(N(v[ii]-expect[ii]))),'sha':H(p.tobytes())};rows.append(row)
  if save:p.tofile(O/f'{k}-{tag}-135.f32')
 return loss,stationary,ml,rows
Y=X.copy();history=[];dt=1/steps;wfit=w[fitIDs];xfit=X[fitIDs];speed=N(om)*N(P-c0).max()+N(d);print('CONFIG',tag,'fit points',len(fitIDs),'pin',len(B),len(P),'maxPinSpeed',speed,flush=True)
for i in range(steps):
 t=i*dt;p=Y[fitIDs];cells=np.floor(p/spacing).astype(int);_,j=np.unique(cells,axis=0,return_index=True);# choose center grid averages, avoid arbitrarily picking extreme weight
 uniq,inv=np.unique(cells,axis=0,return_inverse=True);cen=np.zeros((len(uniq),3));np.add.at(cen,inv,p);cen/=np.bincount(inv)[:,None]
 hard=np.concatenate([B,anchor(t,P),anchor(t+.5*dt,P),anchor(t+dt,P)]);minDist=cKDTree(hard).query(cen)[0]-speed*dt/4.;rad=np.minimum(radius,.88*minDist);keep=rad>2;cen=cen[keep];rad=rad[keep];Bv=basis(p,cen,rad)
 # Feed-forward plus feedback toward original weighted target, avoid
 # instantaneous impossible correction. Soft targets not promoted to pins.
 T0=desired(t,xfit,wfit);T1=desired(t+dt,xfit,wfit);ff=(T1-T0)/dt;fb=(T0-p)*gain/max(dt,.12);tar=ff+fb-base_vel(p,base_params(t+.5*dt));norm=N(tar);tar*=np.minimum(1,95/np.maximum(norm,1e-9))[:,None]
 W=np.repeat(fitW,3);BB=Bv.multiply(W[:,None]).tocsr();rhs=(tar*fitW[:,None]).ravel();sol=lsqr(BB,rhs,damp=reg,atol=1e-5,btol=1e-5,iter_lim=140);coef=sol[0].reshape(-1,Bdim)
 # soft cap coefficient norm to constrain field excursions, no owner shift
 z=N(coef);coef*=np.minimum(1,75/np.maximum(z,1e-9))[:,None]
 pp=[base_params(t),base_params(t+.5*dt),base_params(t+dt)];vel=lambda z,par:base_vel(z,par)+local_vel(z,cen,rad,coef)
 k1=vel(Y,pp[0]);k2=vel(Y+.5*dt*k1,pp[1]);k3=vel(Y+.5*dt*k2,pp[1]);k4=vel(Y+dt*k3,pp[2]);Y+=dt*(k1+2*k2+2*k3+k4)/6
 pinErr=max(N(Y[w==0]-B).max(initial=0),N(Y[w==1]-anchor(t+dt,P)).max(initial=0));assert pinErr<.002,(i,pinErr)
 targetErr=N(Y[fitIDs]-T1);row={'step':i,'time':t,'centersMm':cen.tolist(),'radiiMm':rad.tolist(),'coefficients':coef.tolist(),'fitResidual':float(sol[3]),'iterations':int(sol[2]),'targetErrorMedianMm':float(np.median(targetErr)),'targetErrorP90Mm':float(np.quantile(targetErr,.9)),'ownerErrorMm':float(pinErr)};history.append(row);print('STEP',i,len(cen),'fit error',round(row['targetErrorMedianMm'],3),'pin',pinErr,flush=True)
 # Durable partial field receipts. No partial pose considered accepted.
 (O/f'{tag}-135.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'radiusMm':radius,'spacingMm':spacing,'reg':reg,'gain':gain,'mode':mode,'steps':steps,'history':history,'complete':False,'releaseReady':False},separators=(',',':')))
loss,st,ml,rows=metric(Y,True);out={'scope':__doc__,'tag':tag,'radiusMm':radius,'spacingMm':spacing,'reg':reg,'gain':gain,'mode':mode,'steps':steps,'history':history,'shapeLoss':loss,'shapeBad':sum(q['edgeBad']+q['areaBad']for q in rows),'stationarySoft':st,'moveLoss':ml,'rows':rows,'complete':True,'releaseReady':False};(O/f'{tag}-135.json').write_text(json.dumps(out,indent=2));print('FINAL',tag,out['shapeBad'],loss,st,ml,[(q['muscle'],q['nearMovementRatioMedian'],q['edgeBad'],q['areaBad'])for q in rows],flush=True)
