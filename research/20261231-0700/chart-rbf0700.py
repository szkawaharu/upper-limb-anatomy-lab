"""Pin-excluding compact C2 source field correction of stock-informed
relative screw chart with absolute shape and sampled contact objectives.
Full vertex directional guard remains exact numerically; not a certified
interior volume, surface contact or continuous time result."""
from pathlib import Path
import numpy as np,json,sys,itertools
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix,vstack
from scipy.optimize import minimize,LinearConstraint,brentq
# Reuse exact same verified source, shape loss, bone orbit and contact witness
# objective definitions; no previous new candidate is adopted.
bw=float(sys.argv[1]);pw=float(sys.argv[2]);spacing=float(sys.argv[3]);rmax=float(sys.argv[4])
src=Path('work0700/chart-joint-target0700.py').read_text();save=sys.argv;sys.argv=['chart-joint-target0700.py','3',str(bw),str(pw)];exec(compile(src[:src.index('old=json.load(')],'chart-definition','exec'));sys.argv=save
tag=f'chart-rbf-b{bw:g}-p{pw:g}-s{spacing:g}-r{rmax:g}'
old=json.load(open(OLD/'deltstockchart3-det.json'));oldterms=np.array(old['terms']);A0,G0=basis(z,oldterms);c0=np.array(old['selected']['params']);p0=A0@c0;g0=np.stack([g@c0 for g in G0],1)
# Centers from sampled bone-adverse and exact contact witness source vertices.
ids=np.unique(np.r_[oi,CA.ravel(),CB[Si].ravel()]);ids=ids[~pin[ids]];cell=np.floor(X[ids]/spacing).astype(int);_,inv=np.unique(cell,axis=0,return_inverse=True);centers=[]
for i in range(inv.max()+1):
 p=X[ids[inv==i]];centers.append(p[np.argmin(N(p-p.mean(0)))])
C=np.array(centers);rad=np.minimum(rmax,.9*cKDTree(X[pin]).query(C)[0]);valid=rad>.6;C=C[valid];rad=rad[valid];K=len(C);tree=cKDTree(X);rr=[];cc=[];vv=[];gg=[[],[],[]]
for j,(c,r)in enumerate(zip(C,rad)):
 ix=np.array(tree.query_ball_point(c,r),int);d=X[ix]-c;q=N(d)/r;m=q<1;ix=ix[m];d=d[m];q=q[m];rr.extend(ix);cc.extend([j]*len(ix));vv.extend((1-q)**4*(1+4*q));g=-20*(1-q[:,None])**3*d/r**2
 for l in range(3):gg[l].extend(g[:,l])
B=csr_matrix((vv,(rr,cc)),shape=(len(X),K));BG=[csr_matrix((v,(rr,cc)),shape=B.shape)for v in gg];assert not np.any(B[pin].getnnz(1))
print('RBF',tag,K,'active',int(np.count_nonzero(B.getnnz(1))),'pinExact',int(pin.sum()),flush=True)
act=np.flatnonzero(np.asarray(B.getnnz(1))>0);asf=np.intersect1d(act,softB);as0=np.intersect1d(act,softA)
def unclip(v,lower):
 if v==0:return -np.inf if lower else 0.
 if v==1:return 1. if lower else np.inf
 if v<.015:return brentq(lambda u:.015*(6*u**3-8*u**4+3*u**5)-v,0,1)*.015
 if v>.985:return 1-unclip(1-v,not lower)
 return v
loS=np.array([unclip(max(.8*w[i],target0[i]-.12),True)for i in asf])-p0[asf];hiS=np.array([unclip(min(.6,2*w[i]+.08),False)for i in as0])-p0[as0]
CGS=vstack([B[asf],B[as0]],format='csr');LS=np.r_[loS,np.full(len(as0),-np.inf)];US=np.r_[np.full(len(asf),np.inf),hiS]
DB=[];D0=[]
for a in angles:
 u=poses[a][8];DB.append(sum(BG[j][act].multiply(u[act,j,None])for j in range(3)));D0.append(np.sum(g0[act]*u[act],1))
DB=vstack(DB,format='csr');D0=np.concatenate(D0);LD=lower-D0;UD=upper-D0
assert np.all(LS<=1e-7)and np.all(US>=-1e-7)and np.all(LD<=1e-7)and np.all(UD>=-1e-7)
Cfull=vstack([CGS,DB],format='csr');Lfull=np.r_[LS,LD];Ufull=np.r_[US,UD]
def project(c):
 d=Cfull@c;h=np.isfinite(Ufull)&(d>0);l=np.isfinite(Lfull)&(d<0);a=1.
 if np.any(h):a=min(a,float((Ufull[h]/d[h]).min()))
 if np.any(l):a=min(a,float((Lfull[l]/d[l]).min()))
 a=max(0.,min(a,1.));return c*(a if a==1 else a*.999999),a
calls=0
def fun(c):
 global calls
 raw=p0+B@c;t,fac=smoothclip(raw);err=t-target;v=float(np.sum(weights*err*err)+.0005*np.sum(c*c));g=B.T@(2*weights*err*fac)+.001*c;sl,sg,ss,so=bone_loss(t);v+=bw*sl;g+=bw*(B.T@(sg*fac));loss=0;grad=np.zeros(len(t));pc=0;pv=0
 for a in angles:
  Y,dv=pose(t,a);l,gy,cnt=penalty(Y);loss+=l;grad+=np.sum(gy*dv,1)*fac
  if a==135 and pw:
   l2,gy2,pc,pv=pairloss(Y);v+=pw*l2;g+=pw*(B.T@(np.sum(gy2*dv,1)*fac))
 calls+=1
 if calls%25==0:print('obj',calls,round(v,5),round(loss,5),'bone',round(ss,4),so,'planes',pc,round(pv,4),flush=True)
 return v+20*loss/len(angles),g+20/len(angles)*(B.T@grad)
# Hard constraints from all original source vertices, generated iteratively.
rng=np.random.default_rng(135);sel=set(rng.choice(len(DB.indptr)-1,min(1000,len(DB.indptr)-1),replace=False).tolist());sel.update(np.argpartition(LD,-min(250,len(LD)))[-min(250,len(LD)):].tolist());sel.update(np.argpartition(UD,min(250,len(UD)-1))[:min(250,len(UD))].tolist())
c=np.zeros(K);history=[];best=None
for it in range(5):
 idx=np.array(sorted(sel),int);CM=vstack([CGS,DB[idx]],format='csr').toarray();lo=np.r_[LS,LD[idx]];hi=np.r_[US,UD[idx]];p=minimize(fun,c,jac=True,constraints=[LinearConstraint(CM,lo,hi)],bounds=[(-.5,.5)]*K,method='SLSQP',options={'maxiter':55,'ftol':1e-8})
 trial=p.x;rawv=DB@trial;vi=np.flatnonzero((rawv<LD-1e-7)|(rawv>UD+1e-7));c,facScale=project(trial);raw=p0+B@c;t,fac=smoothclip(raw);gr=g0+np.stack([b@c for b in BG],1);gr*=fac[:,None];rows=[];ss=bone_loss(t);pc=pairloss(pose(t,135)[0]);v=DB@c;vv=np.flatnonzero((v<LD-1e-7)|(v>UD+1e-7))
 for a in angles:
  Y,_=pose(t,a);det=1+np.sum(gr*poses[a][8],1);rows.append(geometry(Y,a,det))
 err=float(np.abs(t[pin]-w[pin]).max(initial=0));rr={'iteration':it,'success':bool(p.success),'message':p.message,'coefs':c.tolist(),'constraintRows':len(idx),'proposedViolations':len(vi),'rawDirectionalViolations':len(vv),'feasibleScale':facScale,'boneSlack':ss[2],'boneOutside':ss[3],'planeViolations':pc[2],'planeMaxViolationMm':pc[3],'planeLoss':pc[0],'shapeBad':sum(x['edgeBad']+x['areaBad']for x in rows),'visibleBad':sum(x['visibleBadFaces']for x in rows),'detBad':sum(x['detBad']for x in rows),'pinError':err,'rows':rows,'objective':float(fun(c)[0])};history.append(rr);print('ITER',it,{k:v for k,v in rr.items()if k not in ('coefs','rows')},flush=True)
 score=(err>1e-8,rr['detBad'],len(vv),rr['objective'])
 if best is None or score<best[0]:best=(score,rr,c.copy())
 if len(vi):
  ex=np.maximum(LD[vi]-rawv[vi],rawv[vi]-UD[vi]);sel.update(vi[np.argsort(-ex)[:min(800,len(vi))]].tolist())
 if it>1 and not len(vi):break
if best:
 c=best[2];raw=p0+B@c;t,fac=smoothclip(raw);gr=(g0+np.stack([b@c for b in BG],1))*fac[:,None];O=OUT;rows=[]
 for a in angles:
  Y,_=pose(t,a);det=1+np.sum(gr*poses[a][8],1);rows.append(geometry(Y,a,det,tag))
 (O/(tag+'.json')).write_text(json.dumps({'scope':__doc__,'tag':tag,'spacingMm':spacing,'radiusMm':rmax,'centersMm':C.tolist(),'radiiMm':rad.tolist(),'baseTag':'deltstockchart3-det','history':history,'selected':best[1],'allGeometry':rows,'releaseReady':False},indent=2));print('FINAL',tag,[(r['angle'],r['edgeBad'],r['areaBad'],r['visibleBadFaces'],r['detBad'])for r in rows],flush=True)
