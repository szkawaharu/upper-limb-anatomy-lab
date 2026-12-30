"""Research-only local stock-informed middle-deltoid scar/humeral relative screw chart.
Compact C2 Wendland bumps; fixed owner and soft source-near motion retained.
LP uses source vertex weights, exact SE(3) screw velocity and discrete edge /
face ratio Jacobians at four verified rig poses. Guarded nonlinear line
search checks shape and sampled determinant; pointwise R7 clearance interval
only. This is not an adopted geometry or a continuous tissue certificate."""
from pathlib import Path
import numpy as np,json,sys,itertools,osqp
from scipy.sparse import diags,csc_matrix
from scipy.optimize import linprog,brentq
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix,coo_matrix,eye,hstack,vstack
src=Path('work0600/deltoid-coupled0600.py').read_text();exec(compile(src[:src.index('base=[]')],'deltoid-source','exec'))
orb=json.load(open(O/'deltoid-coupled-orbits0600.json'));rows=[r for r in orb['perVertex']if r['sharedSegments']];ids=np.array([r['id']for r in rows],int)
baseDoc=json.load(open(O/'deltcoupled4-det.json'));base=baseDoc['selected'];terms=np.array(baseDoc['terms']);A,G=basis(z,terms);c0=np.array(base['params']);p0=A@c0;g0=np.stack([g@c0 for g in G],1)
radii=[float(v) for v in sys.argv[1].split(',')];spacing=float(sys.argv[2]);mode=sys.argv[3];tag='deltcoupled-qp-'+sys.argv[1].replace(',','_')+'-'+sys.argv[2]+'-'+mode
# centers at representative original source vertices with additional grid coverage.
Q=X[ids];cell=np.floor(Q/spacing).astype(int);_,inv=np.unique(cell,axis=0,return_inverse=True);centers=[]
for i in range(inv.max()+1):
 p=Q[inv==i];centers.append(p[np.argmin(N(p-p.mean(0)))])
centers=np.array(centers);CR=[(c,r)for r in radii for c in centers];C=np.array([q[0]for q in CR]);rad=np.minimum(np.array([q[1]for q in CR]),.92*cKDTree(X[pin]).query(C)[0]);good=rad>.2;C=C[good];rad=rad[good];CR=list(zip(C,rad));K=len(C);tree=cKDTree(X);rr=[];cc=[];vv=[];gg=[[],[],[]]
for j,(c,r)in enumerate(CR):
 ix=np.array(tree.query_ball_point(c,r),int);d=X[ix]-c;q=N(d)/r;m=q<1;ix=ix[m];d=d[m];q=q[m];rr.extend(ix);cc.extend([j]*len(ix));vv.extend((1-q)**4*(1+4*q));g=-20*(1-q[:,None])**3*d/r**2
 for a in range(3):gg[a].extend(g[:,a])
B=csr_matrix((vv,(rr,cc)),shape=(len(X),K));BG=[csr_matrix((v,(rr,cc)),shape=B.shape)for v in gg];active=np.flatnonzero(np.asarray(B.getnnz(1))>0);print('basis',K,'active',len(active),'pins',int(pin[active].sum()),'soft',len(np.intersect1d(active,softB)),flush=True)
def unclip(v,lower):
 if v==0:return -np.inf if lower else 0.
 if v==1:return 1. if lower else np.inf
 if v<.015:return brentq(lambda u:.015*(6*u**3-8*u**4+3*u**5)-v,0,1)*.015
 if v>.985:return 1-unclip(1-v,not lower)
 return v
lo=[];hi=[]
for r in rows:
 w0=r['nearestClear'];s=next(q for q in r['sharedSegments']if q[0]-1e-9<=w0<=q[1]+1e-9);lo.append(unclip(s[0],True));hi.append(unclip(s[1],False))
lo=np.array(lo);hi=np.array(hi);tids=ids
# exact original vertex constraints and motion floor in true clipped weight
ap=active[pin[active]];asf=np.intersect1d(active,softB);as0=np.intersect1d(active,softA);gg=np.linspace(0,1,81);L=np.zeros((len(X),len(gg)))
for i,t in enumerate(gg):
 for a in angles:
  Y,_=pose(np.full(len(X),t),a);L[:,i]+=np.sum((Y-stock[a].astype(float)/S)**2,1)
target0=gg[np.argmin(L,axis=1)];target0[pin]=w[pin];low=np.array([unclip(max(.8*w[i],target0[i]-.14),True)for i in asf]);high=np.array([unclip(min(.6,2*w[i]+.08),False)for i in as0])
pmat=vstack([B[ap[w[ap]==0]],-B[ap[w[ap]==1]],-B[asf],B[as0]],format='csr');prhs=np.r_[-p0[ap[w[ap]==0]],p0[ap[w[ap]==1]]-1,p0[asf]-low,high-p0[as0]]
# global edge and face IDs, affected subset.
LE0=LE;AR0=AR;am=np.zeros(len(X),bool);am[active]=True;ei=np.flatnonzero(am[E].any(1));fi=np.flatnonzero(am[F].any(1));EE=E[ei];FF=F[fi];le=LE0[ei];ar0=AR0[fi]
# Reuse verified actual relative A/B screw; raw weight directional matrix.
relposes=poses;poseBase=pose;Dms={a:sum(BG[j].multiply(p[8][:,j,None])for j in range(3)).tocsr()for a,p in relposes.items()}
def field(c):
 raw=p0+B@c;t,fac=smoothclip(raw);grad=g0+np.stack([b@c for b in BG],1);return raw,t,fac,grad
def pos(t,a):return poseBase(t,a)
def shape(Y,dY=None):
 d=Y[EE[:,1]]-Y[EE[:,0]];l=N(d);er=l/le;p=Y[FF];u=p[:,1]-p[:,0];v=p[:,2]-p[:,0];cr=np.cross(u,v);ar=N(cr);rat=ar/ar0
 if dY is None:return np.r_[er,rat]
 # derivative per vertex scalar weight, composed with B. 
 ed=d/l[:,None]/le[:,None];eg=np.stack([-ed,ed],1);nn=cr/ar[:,None];b=np.cross(v,nn)/ar0[:,None];c=np.cross(nn,u)/ar0[:,None];ag=np.stack([-b-c,b,c],1)
 def comp(face,g):
  h=np.sum(g*dY[face],2);return sum(B[face[:,i]].multiply(h[:,i,None])for i in range(face.shape[1])).tocsr()
 return np.r_[er,rat],vstack([comp(EE,eg),comp(FF,ag)],format='csr')
def evaluate(c,wantjac=False):
 raw,t,fac,gr=field(c);out={}
 for a in relposes:
  Y,V=pos(t,a);u=relposes[a][8];Dm=Dms[a];det=1+fac*np.sum(gr*u,1)
  # pose values use F32 for exact guard; derivatives F64
  y=(Y*S).astype('<f4').astype(float)/S
  if wantjac:
   q,J=shape(Y,V*fac[:,None]);q=shape(y)
   # true clip derivative derivative, exact polynomial derivative with eps=.015
   s=np.zeros(len(raw))
   for upper in (False,True):
    x=1-raw if upper else raw;m=(x>0)&(x<.015);z=x[m]/.015;s[m]=(36*z-96*z*z+60*z*z*z)/.015*(-1 if upper else 1)
   Jd=Dm.multiply(fac[:,None])+B.multiply((s*np.sum(gr*u,1))[:,None]);out[a]=(y,q,det,J,Jd)
  else:out[a]=(y,shape(y),det)
 return raw,t,out
zero=np.zeros(K);_,t0,ref=evaluate(zero);lims={a:(np.minimum(.5,v[1]),np.maximum(2,v[1]))for a,v in ref.items()}
def assess(c):
 raw,t,r=evaluate(c);err=max(float(np.maximum(np.maximum(.8*w[asf],target0[asf]-.14)-t[asf],0).max(initial=0)),float(np.maximum(t[as0]-np.minimum(.6,2*w[as0]+.08),0).max(initial=0)));per=[];hard=0
 for a,(Y,q,d)in r.items():
  low,high=lims[a];g=int(((q<low-1e-5)|(q>high+1e-5)).sum());new=int((((q<.5)|(q>2))&((ref[a][1]>=.5)&(ref[a][1]<=2))).sum());db=int(((d<.5)|(d>2)).sum());per.append(dict(angle=a,shapeBad=int(((q<.5)|(q>2)).sum()),shapeGuard=g,newShape=new,detBad=db,detMin=float(d.min()),detMax=float(d.max())));hard+=g+db+new
 pe=float(np.abs(t[pin]-w[pin]).max(initial=0));loss=np.maximum(lo-raw[ids],0)+np.maximum(raw[ids]-hi,0)
 return dict(targetSlack=float(loss.sum()),targetOutside=int((loss>1e-7).sum()),maxSlack=float(loss.max()),shapeDetGuard=hard,pinError=pe,softError=err,rows=per,maxWeightDelta=float(np.max(np.abs(t-t0)))),r
baseq,_=assess(zero);print('base',baseq,flush=True)
# Linearized LP with per-target slack and coefficient L1. Iterative nonlinear guard.
c=zero.copy();best=baseq;hist=[];nT=len(ids);I=eye(K,format='csr');IT=eye(nT,format='csr');empty=lambda n,m:csr_matrix((n,m));stale=0;shapeCuts={a:[set(),set()]for a in relposes}
# shape constraints generated for all near-bound elements, not just existing bad.
for it in range(12):
 raw,t,ev=evaluate(c,True);hardm=[pmat];hardrhs=[prhs-pmat@c]
 trust=.018 if it<4 else .025
 for a,(Y,rat,det,J,Jd)in ev.items():
  if mode!='orbit':
   # require analytic determinant positive sampled range. Already-passing
   # values retain 0.001 reserve where present.
   d=det[active];j=Jd[active].tocsr();rd=np.asarray(abs(j).sum(1)).ravel();l=np.minimum(np.maximum(d-.5,0),.001);h=np.minimum(np.maximum(2-d,0),.001);ml=(rd>0)&(d-.5<rd*trust+.001);mh=(rd>0)&(2-d<rd*trust+.001)
   hardm.extend([-j[ml],j[mh]]);hardrhs.extend([d[ml]-.5-l[ml],2-d[mh]-h[mh]])
  if mode=='guard':
   L,U=lims[a];rr=np.asarray(abs(J).sum(1)).ravel();ml=(rr>0)&(rat-L<rr*trust+.002);mh=(rr>0)&(U-rat<rr*trust+.002);l=np.minimum(np.maximum(rat-L,0),.0002);h=np.minimum(np.maximum(U-rat,0),.0002)
   for z0,mask,rv in [(0,ml,l),(1,mh,h)]:
    if shapeCuts[a][z0]:
     ii=np.array(sorted(shapeCuts[a][z0]),int);ii=ii[rr[ii]>0];mask[ii]=True;rv[ii]=np.minimum(np.maximum(rv[ii],.0002),np.maximum((rat-L if z0==0 else U-rat)[ii],0))
   hardm.extend([-J[ml],J[mh]]);hardrhs.extend([rat[ml]-L[ml]-l[ml],U[mh]-rat[mh]-h[mh]])
 M=vstack(hardm,format='csr');rhs=np.concatenate(hardrhs);hn=np.isfinite(hi);ln=np.isfinite(lo)
 mat=vstack([hstack([M,empty(M.shape[0],K+nT)]),hstack([B[ids[hn]],empty(hn.sum(),K),-IT[hn]]),hstack([-B[ids[ln]],empty(ln.sum(),K),-IT[ln]]),hstack([I,-I,empty(K,nT)]),hstack([-I,-I,empty(K,nT)])],format='csr')
 br=np.r_[rhs,hi[hn]-raw[ids[hn]],raw[ids[ln]]-lo[ln],np.zeros(2*K)];obj=np.r_[np.zeros(K),np.full(K,.025),np.ones(nT)]
 zeroTrial=np.r_[np.zeros(2*K),np.maximum(lo-raw[ids],0)+np.maximum(raw[ids]-hi,0)+1e-7]
 print('zeroTrial max violation',float(np.max(mat@zeroTrial-br)),'constraint rows',mat.shape[0],flush=True)
 norm=np.maximum(1.,np.maximum(np.asarray(abs(mat).max(axis=1).toarray()).ravel(),np.abs(br)));mat=mat.multiply(1/norm[:,None]).tocsr();br=br/norm
 # Convex QP with explicit box and one-sided linear constraints.
 # Preserve feasible zero increment (no replacement or relaxed threshold).
 nvar=2*K+nT
 norms=np.maximum(1.,np.maximum(np.asarray(abs(mat).max(axis=1).toarray()).ravel(),np.abs(br)))
 mat=mat.multiply(1/norms[:,None]).tocsr();br=br/norms
 eyeall=eye(nvar,format='csr');AA=vstack([mat,eyeall],format='csc')
 lower=np.r_[np.full(mat.shape[0],-np.inf),np.full(K,-trust),np.zeros(K+nT)]
 upper=np.r_[br,np.full(K,trust),np.full(K+nT,np.inf)]
 x0=np.r_[np.zeros(2*K),np.maximum(lo-raw[ids],0)+np.maximum(raw[ids]-hi,0)+1e-7]
 # modest squared slack and coefficient penalty in addition to L1.
 P=diags(np.r_[np.full(K,.05),np.full(K,.005),np.full(nT,.5)],format='csc')
 solver=osqp.OSQP();solver.setup(P=P,q=obj,A=AA,l=lower,u=upper,verbose=False,eps_abs=1e-8,eps_rel=1e-7,max_iter=15000,time_limit=25,polishing=True)
 solver.warm_start(x=x0);sol=solver.solve()
 if sol.x is None:print('qp fail',it,sol.info.status,flush=True);break
 print('QP',it,sol.info.status,'iterations',sol.info.iter,'zeroTrial',float(np.max(mat@x0-br)),'maxLinearResidual',float(np.max(mat@sol.x-br)),flush=True)
 accepted=False
 for step in (1,.5,.25,.125,.0625,.03125):
  trial=c+step*sol.x[:K];q,r=assess(trial)
  if q['pinError']>0 or q['softError']>1e-9:continue
  if mode!='orbit' and any(v['detBad'] for v in q['rows']):continue
  if mode=='guard' and q['shapeDetGuard']:
   if step>=.125:
    for a,(Y,rat,det)in r.items():
     lo0a,hi0a=lims[a];shapeCuts[a][0].update(map(int,np.flatnonzero(rat<lo0a-1e-5)));shapeCuts[a][1].update(map(int,np.flatnonzero(rat>hi0a+1e-5)))
   continue
  if q['targetSlack']>=best['targetSlack']-1e-6:continue
  c=trial;best=q;hist.append(dict(iteration=it,step=step,**q));print('ACCEPT',it,step,q,flush=True);accepted=True;break
 if not accepted:
  print('REJECT',it,'last',q,flush=True);stale+=1
  if stale>=4:break
 else:stale=0
 if best['targetSlack']<1e-5:break
q,r=assess(c);report={'scope':__doc__,'tag':tag,'radiusMm':radii,'spacingMm':spacing,'mode':mode,'centersMm':C.tolist(),'radiiMm':rad.tolist(),'coefs':c.tolist(),'baseline':baseq,'history':hist,'final':q,'releaseReady':False}
O=Path('work0700/results');out=[]
for a,(Y,rat,det)in r.items():
 row=geometry(Y,a,det,tag);out.append(row)
report['allGeometry']=out
(O/(tag+'.json')).write_text(json.dumps(report,indent=2));print('FINAL',tag,q,[(x['angle'],x['edgeBad']+x['areaBad'],x['visibleBadFaces'],x['nearBStationaryRelativeA'])for x in out],flush=True)
