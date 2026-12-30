"""Middle and posterior deltoid: ONE shared spatial scalar source chart along actual relative
scapula/humerus SE(3) screw, exact prior owner masks. Shape optimization
uses all original edges/triangles and source-related visible face IDs, five
measured rig poses. Analytic sampled determinant, not continuous, tissue
volume or clinical validation. Research-only candidate."""
from pathlib import Path
import numpy as np,json,gzip,itertools,sys,hashlib
from scipy.spatial.transform import Rotation
from scipy.optimize import linprog,minimize,LinearConstraint
D=Path('work0330');R=Path('/tmp/stock-trap0330/reference');O=Path('work0600/results');S=.00555;k='v60DeltMid';H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1)
keys=['v60DeltMid','v60DeltPost'];xs=[];ws=[];fs=[];regions=[];softA=[];softB=[];visible=[];boundary=[];start=0;fstart=0;faceRegions=[];vis=json.load(open('work0530/results/visible-boundary0530.json'))
for k0 in keys:
 x=np.fromfile(R/f'{k0}-rest.bin','<f4').reshape(-1,3).astype(float)/S;ww=np.fromfile(R/f'{k0}-weights.bin','<f4').astype(float);f=np.fromfile(R/f'{k0}-faces.bin','<u4').reshape(-1,3);anchors=json.load(open(O/('deltoid-anchors0600.json'if k0=='v60DeltMid'else'deltoid-post-anchors0600.json')))
 xs.append(x);ws.append(ww);fs.append(f+start);regions.append(slice(start,start+len(x)));faceRegions.append(slice(fstart,fstart+len(f)));softA.extend((np.array(anchors['nearA3mmWeightBelow025'],int)+start).tolist());softB.extend((np.union1d(np.array(anchors['nearB3mmWeightAbove05'],int),np.array(anchors['highWeightAbove08'],int))+start).tolist());visible.extend((np.unique([i for r in vis['rows']for q in r['muscles']if q['muscle']==k0 for i in q['visibleBadFaceIDs']]).astype(int)+fstart).tolist());boundary.extend((np.unique([i for r in vis['rows']for q in r['muscles']if q['muscle']==k0 for i in q['boundaryFaceIDs']]).astype(int)+fstart).tolist());start+=len(x);fstart+=len(f)
X=np.concatenate(xs);w=np.concatenate(ws);F=np.concatenate(fs);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);LE=N(X[E[:,1]]-X[E[:,0]]);AR=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));assert LE.min()>0 and AR.min()>0;pin=(w==0)|(w==1);softA=np.array(softA,int);softA=softA[~pin[softA]];softB=np.array(softB,int);softB=softB[~pin[softB]];visible=np.array(visible,int);boundary=np.array(boundary,int)
fw=np.ones(len(F));fw[visible]=3;fw[boundary]=2.5;fw[np.intersect1d(visible,boundary)]=5;ev=np.unique(F[np.union1d(visible,boundary)]);ew=np.ones(len(E));ew[np.isin(E,ev).any(1)]=2
ctr=X.mean(0);scale=X.std(0);z=(X-ctr)/scale;rig0=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));angles=(30,60,90,135,171);rigs={a:next(q['bones']for q in rig0['stockFrames']if q['angle']==a and q['yaw']==315)for a in angles}
poses={};stock={}
for a,b in rigs.items():
 A=b['scapula'];B=b['humerus'];RA=Rotation.from_quat(A['q']);RB=Rotation.from_quat(B['q']);ta=np.array(A['p'])/S-RA.apply(np.array(A['rest'])/S);tb=np.array(B['p'])/S-RB.apply(np.array(B['rest'])/S);Rrel=RA.inv()*RB;trans=RA.inv().apply(tb-ta);r0=ctr;d=Rrel.apply(r0)+trans-r0;om=Rrel.as_rotvec();th=N(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;V=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;vel=np.linalg.solve(V,d);u=np.cross(om,X-r0)+vel;YA=RA.apply(X)+ta;YB=RB.apply(X)+tb;poses[a]=(RA,ta,r0,om,th,K,K2,vel,u,YA,YB);root=R.parent if a<=90 else Path('/tmp/stock-trap-high0330');stock[a]=np.concatenate([np.fromfile(root/f'{k0}-{a}.f32','<f4').reshape(-1,3)for k0 in keys]);assert N(stock[a][w==0].astype(float)/S-YA[w==0]).max(initial=0)<.001 and N(stock[a][w==1].astype(float)/S-YB[w==1]).max(initial=0)<.001
def smoothclip(v,eps=.015):
 t=np.clip(v,0,1);dv=((v>0)&(v<1)).astype(float)
 for upper in (False,True):
  a=1-v if upper else v;m=(a>0)&(a<eps);u=a[m]/eps;val=eps*(6*u**3-8*u**4+3*u**5);t[m]=1-val if upper else val;dv[m]=18*u*u-32*u**3+15*u**4
 return t,dv
def basis(Z,terms):
 p=np.stack([Z**i for i in range(7)],axis=2);A=np.ones((len(Z),len(terms)))
 for j in range(3):A*=p[:,j,terms[:,j]]
 G=[]
 for j in range(3):
  B=np.ones_like(A)
  for l in range(3):B*=p[:,l,np.maximum(terms[:,l]-(l==j),0)]
  G.append(B*terms[:,j][None,:]/scale[j])
 return A,G
def pose(t,a):
 RA,ta,r0,om,th,K,K2,vel,u,YA,YB=poses[a];Q=Rotation.from_rotvec(t[:,None]*om);v=t[:,None,None];tv=(v*np.eye(3)+(1-np.cos(th*v))/th**2*K+(th*v-np.sin(th*v))/th**3*K2)@vel;yl=Q.apply(X-r0)+r0+tv;dv=np.cross(om,yl-r0)+vel;return RA.apply(yl)+ta,RA.apply(dv)
def ratios(Y):
 u=Y[E[:,1]]-Y[E[:,0]];T=Y[F];cr=np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]);return N(u)/LE,N(cr)/AR
def geometry(Y,a,det=None,tag=None):
 P=(Y*S).astype('<f4');err=N(P[pin].astype(float)-stock[a][pin].astype(float))/S;assert err.max(initial=0)<.001;P[pin]=stock[a][pin];y=P.astype(float)/S;er,ar=ratios(y);eb=(er<.5)|(er>2);ab=(ar<.5)|(ar>2);YA=poses[a][-2];YB=poses[a][-1]
 m=N(y-YA);target=N(YB-YA)*w;rel=np.divide(m,target,out=np.zeros_like(m),where=target>.01)
 row={'angle':a,'edgeBad':int(eb.sum()),'areaBad':int(ab.sum()),'visibleBadFaces':int(ab[visible].sum()),'boundaryBadFaces':int(ab[boundary].sum()),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(ar.min()),float(ar.max())],'shapeLoss':float(np.maximum(.5-er,0).sum()+np.maximum(er-2,0).sum()+np.maximum(.5-ar,0).sum()+np.maximum(ar-2,0).sum()),'pinErrorBeforeExactMm':float(err.max(initial=0)),'ownerBytesExact':bool(np.array_equal(P[pin],stock[a][pin])),'meanDistanceToStockMm':float(np.mean(N(y-stock[a].astype(float)/S))),'maxDistanceToStockMm':float(N(y-stock[a].astype(float)/S).max()),'nearBStationaryRelativeA':int((m[softB]<.01).sum()),'nearBRelativeMotionMedianRatio':float(np.median(rel[softB])),'nearBDistanceToRigidBMedianMm':float(np.median(N(y[softB]-YB[softB]))),'sha':H(P.tobytes())}
 if det is not None:row.update({'detRange':[float(det.min()),float(det.max())],'detBad':int(((det<.5)|(det>2)).sum()),'detNonPositive':int((det<=0).sum())})
 sub=[]
 for k0,s0,f0 in zip(keys,regions,faceRegions):
  ei=(E[:,0]>=s0.start)&(E[:,0]<s0.stop);vi=visible[(visible>=f0.start)&(visible<f0.stop)];bi=boundary[(boundary>=f0.start)&(boundary<f0.stop)];near=softB[(softB>=s0.start)&(softB<s0.stop)];sub.append({'muscle':k0,'edgeBad':int(eb[ei].sum()),'areaBad':int(ab[f0].sum()),'visibleBadFaces':int(ab[vi].sum()),'boundaryBadFaces':int(ab[bi].sum()),'nearStationary':int((m[near]<.01).sum()),'nearRelativeMotionMedianRatio':float(np.median(rel[near])),'nearRigidBDistanceMedianMm':float(np.median(N(y[near]-YB[near]))),'meanDistanceToStockMm':float(np.mean(N(y[s0]-stock[a][s0].astype(float)/S))),'sha':H(P[s0].tobytes())})
  if tag:P[s0].tofile(O/f'{k0}-{tag}-{a}.f32')
 row['muscles']=sub
 return row
base=[]
for a in angles:
 row=geometry(stock[a].astype(float)/S,a);base.append(row);print('stock',a,row['edgeBad'],row['areaBad'],row['visibleBadFaces'],row['boundaryBadFaces'],row['nearBStationaryRelativeA'],flush=True)
rawrows=[]
for a in angles:
 Y,_=pose(w,a);r=geometry(Y,a,None,'coupled-original-screw');rawrows.append(r);print('raw screw',a,r['edgeBad'],r['areaBad'],r['visibleBadFaces'],r['meanDistanceToStockMm'],flush=True)
(O/'deltoid-coupled-stock-and-raw0600.json').write_text(json.dumps({'scope':__doc__,'stock':base,'rawOriginalWeightScrew':rawrows,'visibleBadSourceIDs':visible.tolist(),'boundarySourceIDs':boundary.tolist(),'releaseReady':False},indent=2))
# Fit source chart; conservative raw directional derivative cap uses maximum
# of derivative of smooth clipping, protects sampled material determinant.
degree=int(sys.argv[1]);mode=sys.argv[2];tag=f'deltcoupled{degree}-{mode}';terms=np.array([q for q in itertools.product(range(degree+1),repeat=3)if sum(q)<=degree]);A,G=basis(z,terms);n=len(terms);Dmat=np.concatenate([sum(G[j]*poses[a][8][:,j,None]for j in range(3))for a in angles]);lower=-.48/1.512;upper=.98/1.512
C0=np.r_[A[pin],A[softA],A[softB]];lo0=np.r_[np.where(w[pin]==0,-np.inf,1.000001),np.full(len(softA),-np.inf),.72*w[softB]];hi0=np.r_[np.where(w[pin]==0,-.000001,np.inf),np.minimum(.6,w[softA]*2+.08),np.full(len(softB),np.inf)]
# Shared pointwise stock closest scalar as a soft guide, not an attachment.
grid=np.linspace(0,1,81);L=np.zeros((len(X),len(grid)))
for i,t in enumerate(grid):
 for a in angles:
  Y,_=pose(np.full(len(X),t),a);L[:,i]+=np.sum((Y-stock[a].astype(float)/S)**2,1)
target0=grid[np.argmin(L,axis=1)];target0[pin]=w[pin];target=.4*w+.6*target0
lo0[-len(softB):]=np.maximum(.8*w[softB],target0[softB]-.14)
weights=np.ones(len(X));weights[softB]*=3;weights[softA]*=2;weights/=weights.sum();reg=1e-6*np.maximum(terms.sum(1),1)**4;init=np.linalg.lstsq(A*np.sqrt(weights[:,None]),target*np.sqrt(weights),rcond=None)[0]
def basefun(c):
 raw=A@c;t,fac=smoothclip(raw);e=t-target;return np.sum(weights*e*e)+np.sum(reg*c*c),2*A.T@(weights*e*fac)+2*reg*c
def penalty(Y):
 GY=np.zeros_like(Y);u=Y[E[:,1]]-Y[E[:,0]];l=N(u);er=l/LE;log=np.log(np.maximum(er,1e-12));z=log-np.clip(log,np.log(.5),np.log(2));loss=float(np.average(z*z,weights=ew));g=2*ew*z/np.maximum(l,1e-12)/ew.sum();dd=g[:,None]*u/l[:,None];np.add.at(GY,E[:,1],dd);np.add.at(GY,E[:,0],-dd)
 T=Y[F];u=T[:,1]-T[:,0];v=T[:,2]-T[:,0];cr=np.cross(u,v);ar=N(cr);ratio=ar/AR;log=np.log(np.maximum(ratio,1e-12));z=log-np.clip(log,np.log(.5),np.log(2));loss+=float(np.average(z*z,weights=fw));g=2*fw*z/np.maximum(ar,1e-12)/fw.sum();nn=cr/ar[:,None];b=np.cross(v,nn)*g[:,None];c=np.cross(nn,u)*g[:,None];np.add.at(GY,F[:,1],b);np.add.at(GY,F[:,2],c);np.add.at(GY,F[:,0],-b-c);return loss,GY,int(((er<.5)|(er>2)).sum()+((ratio<.5)|(ratio>2)).sum())
calls=0
def shapefun(c):
 global calls
 raw=A@c;t,fac=smoothclip(raw);v,g=basefun(c);loss=0;grad=np.zeros(len(t));bad=[]
 for a in angles:
  Y,dv=pose(t,a);l,gy,cnt=penalty(Y);loss+=l;grad+=np.sum(gy*dv,1)*fac;bad.append(cnt)
 calls+=1
 if calls%30==0:print('objective',calls,round(v,6),round(loss,6),bad,flush=True)
 return v+18*loss/len(angles),g+18/len(angles)*(A.T@grad)
rng=np.random.default_rng(135);sel=set(rng.choice(len(Dmat),800,replace=False).tolist());v=Dmat@init;sel.update(np.argpartition(v,200)[:200].tolist());sel.update(np.argpartition(-v,200)[:200].tolist())
history=[];c=init.copy();best=None
for it in range(4 if mode=='det' else 2):
 idx=np.array(sorted(sel),int)if mode=='det'else np.array([],int);C=np.r_[C0,Dmat[idx]];lo=np.r_[lo0,np.full(len(idx),lower)];hi=np.r_[hi0,np.full(len(idx),upper)];l=np.isfinite(lo);h=np.isfinite(hi);fe=linprog(np.zeros(n),A_ub=np.r_[C[h],-C[l]],b_ub=np.r_[hi[h],-lo[l]],bounds=[(-6,6)]*n,method='highs',options={'time_limit':45})
 if not fe.success:print('LP fail',fe.message,flush=True);break
 if np.any(C@c<lo-1e-7)or np.any(C@c>hi+1e-7):c=fe.x
 fn=basefun if it==0 else shapefun;sol=minimize(fn,c,jac=True,constraints=[LinearConstraint(C,lo,hi)],bounds=[(-6,6)]*n,method='SLSQP',options={'maxiter':50,'ftol':1e-8});c=sol.x;raw=A@c;t,fac=smoothclip(raw);gr=np.stack([g@c for g in G],1)*fac[:,None];rows=[]
 if np.abs(t[pin]-w[pin]).max(initial=0)>1e-8:print('pin reject',flush=True);break
 for a in angles:
  Y,_=pose(t,a);det=1+np.sum(gr*poses[a][8],1);rows.append(geometry(Y,a,det))
 vv=Dmat@c;vi=np.flatnonzero((vv<lower-1e-7)|(vv>upper+1e-7));rr={'iteration':it,'success':bool(sol.success),'message':str(sol.message),'constraintRows':len(idx),'rawDirectionalViolations':len(vi),'params':c.tolist(),'rows':rows,'shapeBad':sum(q['edgeBad']+q['areaBad']for q in rows),'detBad':sum(q['detBad']for q in rows),'visibleBad':sum(q['visibleBadFaces']for q in rows),'nearStationary':sum(q['nearBStationaryRelativeA']for q in rows)};history.append(rr);print('ITER',it,rr['shapeBad'],rr['detBad'],rr['visibleBad'],rr['nearStationary'],[(q['angle'],q['edgeBad'],q['areaBad'],q['detBad'])for q in rows],flush=True)
 score=(rr['nearStationary'],rr['detBad'] if mode=='det'else 0,rr['visibleBad'],rr['shapeBad'])
 if best is None or score<best[0]:best=(score,rr,c.copy())
 if len(vi):
  ex=np.maximum(lower-vv[vi],vv[vi]-upper);sel.update(vi[np.argsort(-ex)[:min(800,len(vi))]].tolist())
 if it>1 and not len(vi):break
 if mode=='free' and it==1:break
 (O/(tag+'.json')).write_text(json.dumps({'scope':__doc__,'tag':tag,'degree':degree,'sourceCenterMm':ctr.tolist(),'sourceScaleMm':scale.tolist(),'terms':terms.tolist(),'history':history,'releaseReady':False},indent=2))
if best:
 c=best[2];t,fac=smoothclip(A@c);gr=np.stack([g@c for g in G],1)*fac[:,None];rows=[]
 for a in angles:
  Y,_=pose(t,a);det=1+np.sum(gr*poses[a][8],1);rows.append(geometry(Y,a,det,tag))
 (O/(tag+'.json')).write_text(json.dumps({'scope':__doc__,'tag':tag,'degree':degree,'sourceCenterMm':ctr.tolist(),'sourceScaleMm':scale.tolist(),'terms':terms.tolist(),'history':history,'selected':best[1],'allGeometry':rows,'releaseReady':False},indent=2));print('FINAL',tag,[(q['angle'],q['edgeBad'],q['areaBad'],q['visibleBadFaces'],q['detBad'])for q in rows],flush=True)
