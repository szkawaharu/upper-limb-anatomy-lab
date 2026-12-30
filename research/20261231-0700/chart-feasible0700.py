"""Joint source scalar SE(3) chart optimization. Shape is an absolute
objective; sampled bone orbit intervals and original exact-contact witness
separations guide a new source map. Hard original owner/motion and sampled
material directional constraints remain. No candidate is a release pass."""
from pathlib import Path
import numpy as np,json,sys,itertools,hashlib
from scipy.optimize import linprog,minimize,LinearConstraint
src=Path('work0600/deltoid-stockfit0600.py').read_text();exec(compile(src[:src.index('base=[]')],'source','exec'))
OLD=O;OUT=Path('work0700/results')
degree=int(sys.argv[1]);bw=float(sys.argv[2]);pw=float(sys.argv[3]);tag=f'chart-feasible-d{degree}-b{bw:g}-p{pw:g}'
terms=np.array([q for q in itertools.product(range(degree+1),repeat=3)if sum(q)<=degree]);A,G=basis(z,terms);n=len(terms);Dmat=np.concatenate([sum(G[j]*poses[a][8][:,j,None]for j in range(3))for a in angles]);lower=-.48/1.512;upper=.98/1.512
target0=np.array(json.load(open(OLD/'deltoid-orbit-fit0600.json'))['sharedTargets']['screw']);target=.35*w+.65*target0;target[pin]=w[pin];weights=np.ones(len(X));weights[softB]=3;weights[softA]=2;weights/=weights.sum();reg=1e-6*np.maximum(terms.sum(1),1)**4
C0=np.r_[A[pin],A[softA],A[softB]];lo0=np.r_[np.where(w[pin]==0,-np.inf,1.000001),np.full(len(softA),-np.inf),np.maximum(.8*w[softB],target0[softB]-.12)];hi0=np.r_[np.where(w[pin]==0,-.000001,np.inf),np.minimum(.6,w[softA]*2+.08),np.full(len(softB),np.inf)]
# Prior bone orbit witnesses are sample-only, not a full bone clearance proof.
orb=json.load(open(OLD/'deltoid-bone-orbits0600.json'));oo=[x for x in orb['perVertex']if x['sharedSegments']];oi=np.array([x['id']for x in oo],int)
segs=[np.array(x['sharedSegments'])for x in oo]
# piecewise nearest interval cost; derivative of clipped true weight.
def bone_loss(t):
 x=t[oi];delta=np.zeros(len(x))
 for i,se in enumerate(segs):
  q=x[i]-np.clip(x[i],se[:,0],se[:,1]);delta[i]=q[np.argmin(abs(q))]
 val=float(np.mean(delta**2));g=np.zeros(len(t));g[oi]=2*delta/len(delta);return val,g,float(np.abs(delta).sum()),int((np.abs(delta)>1e-7).sum())
# Exact binary32 prior contact witnesses at the same actual 135 pose.
Rhi=Path('/tmp/stock-trap-high0330');m=json.load(open('work0500/render-payload/moving-manifest0500.json'));base=json.load(open(OLD/'exact-stock-135-integrated/receipt.json'));cand=json.load(open(OLD/'exact-deltstockchart3-det-135-integrated/receipt.json'))
bas={q['pair'][1]:{tuple(t[:2]):t[3]for t in q['actualHits']}for q in base['rows']};stockV=stock[135].astype(float)/S
def get(k0):
 f=np.fromfile(Rhi/'reference'/f'{k0}-faces.bin','<u4').reshape(-1,3);v=np.fromfile(Rhi/f'{k0}-135.f32','<f4').reshape(-1,3).astype(float)/S
 q=next((q for q in m['rows']if q['kind']==k0 and q['angle']==135 and 'moving'in q['modes']),None)
 if q:
  p=Path('work0500/render-payload')/q['file'];assert H(p.read_bytes())==q['positionSHA'];v=np.fromfile(p,'<f4').reshape(-1,3).astype(float)/S
  if k0=='v59TrapUpper':f=np.fromfile(D/'payload/trap-faces.u32','<u4').reshape(-1,3)
 return v,f
def plane(U,V):
 u=np.roll(U,-1,axis=0)-U;v=np.roll(V,-1,axis=0)-V;na=np.cross(u[0],u[1]);nb=np.cross(v[0],v[1]);ax=np.vstack([na,nb,np.cross(u[:,None],v[None]).reshape(-1,3),np.cross(na,u),np.cross(nb,v),np.eye(3)]);r=N(ax);ax=ax[r>1e-12]/r[r>1e-12,None];a=U@ax.T;b=V@ax.T;sep=b.min(0)-a.max(0);opp=a.min(0)-b.max(0);p=np.r_[sep,opp];i=int(p.argmax());return ax[i%len(ax)]*(1 if i<len(ax)else -1),float(p[i])
CA=[];CB=[];CW=[];CR=[];CS=[];counts={}
for row in cand['rows']:
 k0=row['pair'][1];v,f=get(k0);num=0
 for i,j,st,ty in row['actualHits']:
  if (i,j)in bas[k0]:continue
  aa=F[i];bb=f[j];axis,gap=plane(stockV[aa],v[bb])
  if gap<=1e-9:continue
  CA.append(aa);CB.append(bb if k0==k else [-1,-1,-1]);CW.append(axis);CR.append(min(.02,.25*gap));CS.append(v[bb]@axis);num+=1
 counts[k0]=num
CA=np.array(CA,int);CB=np.array(CB,int);CW=np.array(CW);CR=np.array(CR);CS=np.array(CS);Si=CB[:,0]>=0;print('new contact plane witnesses',len(CA),counts,flush=True)
def pairloss(Y):
 u=np.einsum('nki,ni->nk',Y[CA],CW);v=CS.copy();v[Si]=np.einsum('nki,ni->nk',Y[CB[Si]],CW[Si]);ia=u.argmax(1);ib=v.argmin(1);r=np.arange(len(CA));v0=np.maximum(u[r,ia]-v[r,ib]+CR,0);val=float(np.mean(v0*v0));g=np.zeros_like(Y);d=(2*v0/len(v0))[:,None]*CW;np.add.at(g,CA[r,ia],d);np.add.at(g,CB[Si,ib[Si]],-d[Si]);return val,g,int((v0>0).sum()),float(v0.max(initial=0))
# original absolute source edge/area shape objective
p=Path('work0600/deltoid-stockfit0600.py').read_text();exec(p[p.index('def penalty('):p.index('calls=0')])
old=json.load(open(OLD/'deltstockchart3-det.json'));ol={tuple(q):c for q,c in zip(old['terms'],old['selected']['params'])};init=np.array([ol.get(tuple(q),0.)for q in terms]);c=init.copy()
def project_feasible(candidate):
 # Full linear directional and owner/motion constraints. Use prior exact
 # stock-informed degree3 chart as a feasible reference in degree4 basis.
 # This is a feasibility-preserving line projection, not relaxed constraints.
 C=np.r_[C0,Dmat];lo=np.r_[lo0,np.full(len(Dmat),lower)];hi=np.r_[hi0,np.full(len(Dmat),upper)]
 v0=C@init;d=C@(candidate-init);alpha=1.
 h=np.isfinite(hi)&(d>0);l=np.isfinite(lo)&(d<0)
 if np.any(h):alpha=min(alpha,float(np.min((hi[h]-v0[h])/d[h])))
 if np.any(l):alpha=min(alpha,float(np.min((lo[l]-v0[l])/d[l])))
 alpha=max(0.,min(1.,alpha))
 if alpha<1:alpha*=.999999
 return init+alpha*(candidate-init),alpha
calls=0
def fun(c,wshape=20):
 global calls
 raw=A@c;t,fac=smoothclip(raw);err=t-target;v=float(np.sum(weights*err*err)+np.sum(reg*c*c));g=2*A.T@(weights*err*fac)+2*reg*c;sl,sg,ss,so=bone_loss(t);v+=bw*sl;g+=bw*(A.T@(sg*fac));loss=0;grad=np.zeros(len(t));pc=0;pv=0
 for a in angles:
  Y,dv=pose(t,a);l,gy,cnt=penalty(Y);loss+=l;grad+=np.sum(gy*dv,1)*fac
  if a==135 and pw:
   l2,gy2,pc,pv=pairloss(Y);v+=pw*l2;g+=pw*(A.T@(np.sum(gy2*dv,1)*fac))
 calls+=1
 if calls%25==0:print('objective',calls,round(v,5),round(loss,5),'boneSlack',round(ss,5),so,'planeViol',pc,round(pv,4),flush=True)
 return v+wshape*loss/len(angles),g+wshape/len(angles)*(A.T@grad)
rng=np.random.default_rng(135);sel=set(rng.choice(len(Dmat),1200,replace=False).tolist());v=Dmat@init;sel.update(np.argpartition(v,250)[:250].tolist());sel.update(np.argpartition(-v,250)[:250].tolist())
history=[];best=None
for it in range(5):
 idx=np.array(sorted(sel),int);C=np.r_[C0,Dmat[idx]];lo=np.r_[lo0,np.full(len(idx),lower)];hi=np.r_[hi0,np.full(len(idx),upper)];l=np.isfinite(lo);h=np.isfinite(hi)
 if np.any(C@c<lo-1e-7)or np.any(C@c>hi+1e-7):
  fe=linprog(np.zeros(n),A_ub=np.r_[C[h],-C[l]],b_ub=np.r_[hi[h],-lo[l]],bounds=[(-6,6)]*n,method='highs',options={'time_limit':30})
  if not fe.success:print('LPFAIL',fe.message,flush=True);break
  c,scale0=project_feasible(c);print('FEASIBLE_PATH',scale0,flush=True)
  if np.any(C@c<lo-1e-7)or np.any(C@c>hi+1e-7):c=fe.x
 sol=minimize(fun,c,jac=True,constraints=[LinearConstraint(C,lo,hi)],bounds=[(-6,6)]*n,method='SLSQP',options={'maxiter':90,'ftol':1e-8});c0=sol.x;c,scale0=project_feasible(c0);print('PROJECT_AFTER',scale0,flush=True);raw=A@c;t,fac=smoothclip(raw);gr=np.stack([g@c for g in G],1)*fac[:,None]
 rows=[];ss=bone_loss(t);pc=pairloss(pose(t,135)[0]);vv=Dmat@c;vi0=np.flatnonzero((vv<lower-1e-7)|(vv>upper+1e-7));vv0=Dmat@c0;vi=np.flatnonzero((vv0<lower-1e-7)|(vv0>upper+1e-7))
 for a in angles:
  Y,_=pose(t,a);det=1+np.sum(gr*poses[a][8],1);rows.append(geometry(Y,a,det))
 err=float(np.abs(t[pin]-w[pin]).max(initial=0));rr={'iteration':it,'success':bool(sol.success),'message':sol.message,'params':c.tolist(),'constraintRows':len(idx),'rawDirectionalViolations':len(vi0),'proposedDirectionalViolations':len(vi),'feasibleBlend':scale0,'boneSlack':ss[2],'boneOutside':ss[3],'planeViolations':pc[2],'planeMaxViolationMm':pc[3],'planeLoss':pc[0],'shapeBad':sum(x['edgeBad']+x['areaBad']for x in rows),'visibleBad':sum(x['visibleBadFaces']for x in rows),'detBad':sum(x['detBad']for x in rows),'pinError':err,'rows':rows,'objective':float(fun(c)[0])}
 history.append(rr);print('ITER',it,{k:v for k,v in rr.items()if k not in ('params','rows')},flush=True)
 score=(err>1e-8,rr['detBad'],len(vi0),rr['objective'])
 if best is None or score<best[0]:best=(score,rr,c.copy())
 if len(vi):
  ex=np.maximum(lower-vv0[vi],vv0[vi]-upper);sel.update(vi[np.argsort(-ex)[:min(700,len(vi))]].tolist())
 if it>1 and not len(vi):break
if best:
 c=best[2];t,fac=smoothclip(A@c);gr=np.stack([g@c for g in G],1)*fac[:,None];O=OUT;rows=[]
 for a in angles:
  Y,_=pose(t,a);det=1+np.sum(gr*poses[a][8],1);rows.append(geometry(Y,a,det,tag))
 (O/(tag+'.json')).write_text(json.dumps({'scope':__doc__,'tag':tag,'degree':degree,'boneWeight':bw,'pairWeight':pw,'sourceCenterMm':ctr.tolist(),'sourceScaleMm':scale.tolist(),'terms':terms.tolist(),'history':history,'selected':best[1],'allGeometry':rows,'releaseReady':False},indent=2));print('FINAL',tag,[(q['angle'],q['edgeBad'],q['areaBad'],q['visibleBadFaces'],q['detBad'])for q in rows],flush=True)
