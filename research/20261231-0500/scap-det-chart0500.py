"""Common source spatial screw chart with exact original owner constraints,
soft near-scapula motion, and analytic sampled determinant inequality.
For SE(3) screw map phi_{w(X)}(X), det J=1+grad(w) dot original screw
velocity. Smooth-clamp derivative <=1.512; bounding raw directional
derivative conservatively guards sampled determinant. Constraint generation
over all source vertices, no full continuous certificate."""
from pathlib import Path
import numpy as np,json,sys
from scipy.optimize import minimize, LinearConstraint,linprog
src=Path('work0500/scap-common-chart0500.py').read_text();exec(compile(src[:src.index('fits=[];rows=[]')],'common chart source','exec'))
degree=int(sys.argv[1]);floor=float(sys.argv[2]);name=f'detchart{degree}-{floor:g}';terms=np.array([q for q in itertools.product(range(degree+1),repeat=3)if sum(q)<=degree]);A,G=evalmat(z,terms);dim=len(terms);q0=json.load(open(O/'scap-common-chart0500.json'));initrow=min([p for p in q0['fits']if p['degree']==degree and p['success']],key=lambda p:p['rmse']);init=np.array(initrow['params'])
# Original screw velocity u0(X) and conservative linear raw gradient
# directional derivative matrix. Source normalized mm coordinates.
data={};M=[]
for a in (30,60,90,135):
 b=rigs[a];rot=Rotation.from_quat(b['q']);r0=np.array(b['rest'])/S;p=np.array(b['p'])/S;om=rot.as_rotvec();d=p-r0;th=N(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;V1=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;vel=np.linalg.solve(V1,d);u=np.cross(om,X-r0)+vel;L=sum(G[j]*u[:,j,None]for j in range(3));M.append(L);data[a]=(r0,om,th,K,K2,vel,u,L)
Dmat=np.concatenate(M,axis=0);low=-.499/1.512;high=.999/1.512;# strict bound reserve, not gate relaxation
# All exact endpoint and soft motion floor inequalities.
C0=np.r_[A[pin],A[soft]];lo0=np.r_[np.where(w[pin]==0,-np.inf,1.000001),floor*w[soft]];hi0=np.r_[np.where(w[pin]==0,-.000001,np.inf),np.full(len(soft),np.inf)]
rng=np.random.default_rng(135);sel=set(rng.choice(len(Dmat),1200,replace=False).tolist());# add most initially violated rows in both directions
v=Dmat@init;sel.update(np.argpartition(v,400)[:400].tolist());sel.update(np.argpartition(-v,400)[:400].tolist())
reg=1e-5*np.maximum(terms.sum(1),1)**4
def basefun(c):
 raw=A@c;t,fac=smoothclip(raw);e=t-w;return np.sum(weights*e*e)+np.sum(reg*c*c),2*(A.T@(weights*e*fac))+2*reg*c
def pose(t,a):
 r0,om,th,K,K2,vel,u,L=data[a];R=Rotation.from_rotvec(t[:,None]*om);ta=t[:,None,None];tv=(ta*np.eye(3)+(1-np.cos(th*ta))/th**2*K+(th*ta-np.sin(th*ta))/th**3*K2)@vel;Y=R.apply(X-r0)+r0+tv;dv=np.cross(om,Y-r0)+vel;return Y,dv
# Exact source edge/area gradients over five original meshes, F64
# candidate during minimization; final Float32 shape metrics independently.
EI=[];FI=[];LE=[];AR=[];beg=0
for x,e,f,l,a in zip(xs,es,fs,ls,ars):EI.append(e+beg);FI.append(f+beg);LE.append(l);AR.append(a);beg+=len(x)
E=np.concatenate(EI);F=np.concatenate(FI);LE=np.concatenate(LE);AR=np.concatenate(AR)
def penalty(Y):
 # log shape violation symmetric, robust to large sliver ratios.
 GY=np.zeros_like(Y);d=Y[E[:,1]]-Y[E[:,0]];ll=N(d);er=ll/LE;log=np.log(np.maximum(er,1e-12));e=log-np.clip(log,np.log(.5),np.log(2.));le=float(np.mean(e*e));g=2*e/np.maximum(ll,1e-10)/len(E);dd=g[:,None]*d/np.maximum(ll[:,None],1e-10);np.add.at(GY,E[:,1],dd);np.add.at(GY,E[:,0],-dd)
 T=Y[F];u=T[:,1]-T[:,0];v=T[:,2]-T[:,0];c=np.cross(u,v);an=N(c);ar=an/AR;log=np.log(np.maximum(ar,1e-12));e=log-np.clip(log,np.log(.5),np.log(2.));la=float(np.mean(e*e));g=2*e/np.maximum(an,1e-10)/len(F);nn=c/np.maximum(an[:,None],1e-10);b=np.cross(v,nn)*g[:,None];a=np.cross(nn,u)*g[:,None];np.add.at(GY,F[:,1],b);np.add.at(GY,F[:,2],a);np.add.at(GY,F[:,0],-a-b)
 return le+la,GY,int(((er<.5)|(er>2)).sum()+((ar<.5)|(ar>2)).sum())
calls=0
def shapefun(c):
 global calls
 raw=A@c;t,fac=smoothclip(raw);base,grad=basefun(c);Y,dv=pose(t,135);loss,GY,bad=penalty(Y);g=A.T@(np.sum(GY*dv,1)*fac);calls+=1
 if calls%20==0:print('objective',calls,round(base,6),round(loss,6),bad,flush=True)
 return base+30*loss,grad+30*g
def constraints():
 idx=np.array(sorted(sel),int);C=np.r_[C0,Dmat[idx]];lo=np.r_[lo0,np.full(len(idx),low)];hi=np.r_[hi0,np.full(len(idx),high)];return C,lo,hi
history=[];c=init.copy()
for it in range(8):
 C,lo,hi=constraints();lin=np.isfinite(lo);hin=np.isfinite(hi);Aub=np.r_[C[hin],-C[lin]];bb=np.r_[hi[hin],-lo[lin]]
 # LP feasibility. Initial fit may violate new determinant rows.
 feasible=linprog(np.zeros(dim),A_ub=Aub,b_ub=bb,bounds=[(-5,5)]*dim,method='highs',options={'time_limit':35})
 if not feasible.success:print('INFEASIBLE',it,feasible.message,flush=True);break
 if np.any(C@c<lo-1e-7)or np.any(C@c>hi+1e-7):c=feasible.x
 fn=basefun if it==0 else shapefun
 sol=minimize(fn,c,jac=True,constraints=[LinearConstraint(C,lo,hi)],method='SLSQP',bounds=[(-5,5)]*dim,options={'maxiter':70,'ftol':1e-8})
 c=sol.x;vv=Dmat@c;vi=np.flatnonzero((vv<low-1e-7)|(vv>high+1e-7));t,fac=smoothclip(A@c);grad=np.stack([G0@c for G0 in G],axis=1)*fac[:,None];Y,det=mappts(t,grad,135,'screw');loss,rows=calc(Y,det,135)
 row={'iteration':it,'success':bool(sol.success),'message':str(sol.message),'constraintRows':len(sel),'rawDirectionalViolations':len(vi),'rawDirectionalRange':[float(vv.min()),float(vv.max())],'shapeBad':sum(q['edgeBad']+q['areaBad']for q in rows),'shapeLoss':loss,'detBad':sum(q['sampledDetOutsidePoint5to2']for q in rows),'nearStationary':sum(q['nearStationary']for q in rows),'params':c.tolist(),'rows':rows};history.append(row);print('ITER',it,row['shapeBad'],round(loss,4),'detbad',row['detBad'],'raw violations',len(vi),'msg',sol.message,flush=True)
 (O/f'{name}0500.json').write_text(json.dumps({'scope':__doc__,'degree':degree,'floor':floor,'terms':terms.tolist(),'sourceCenterMm':ctr.tolist(),'sourceScaleMm':scale.tolist(),'history':history,'releaseReady':False},indent=2))
 if it>0 and not len(vi):break
 # Add the worst raw directional violators across all four angles.
 if len(vi):
  ex=np.maximum(low-vv[vi],vv[vi]-high);ix=vi[np.argsort(-ex)[:min(1000,len(vi))]];sel.update(ix.tolist())
if history:
 t,fac=smoothclip(A@c);grad=np.stack([g@c for g in G],axis=1)*fac[:,None];final=[]
 for a in (30,60,90,135):
  Y,det=mappts(t,grad,a,'screw');loss,rows=calc(Y,det,a,name if a==135 else None);r={'angle':a,'shapeLoss':loss,'shapeBad':sum(q['edgeBad']+q['areaBad']for q in rows),'detBad':sum(q['sampledDetOutsidePoint5to2']for q in rows),'nearStationary':sum(q['nearStationary']for q in rows),'rows':rows};final.append(r);print('FINAL',a,r['shapeBad'],r['detBad'],r['nearStationary'],flush=True)
 (O/f'{name}0500.json').write_text(json.dumps({'scope':__doc__,'degree':degree,'floor':floor,'terms':terms.tolist(),'sourceCenterMm':ctr.tolist(),'sourceScaleMm':scale.tolist(),'history':history,'final':final,'releaseReady':False},indent=2))
