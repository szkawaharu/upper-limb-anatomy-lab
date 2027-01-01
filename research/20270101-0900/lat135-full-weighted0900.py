"""Fresh full original LAT active H3 chart, same original topology and
true owner constraints, fixed and sliding hypotheses kept separate.
Common map only (not source owner reassignment). Active material
derivative and all-plane area limits unchanged; exact complete
retained-domain injectivity and encoded self/bone/other-muscle/
visual/continuous/physical-device QA are mandatory at actual endpoint.
Source-related forward guards and reciprocal soft guide are internal
optimization witnesses, not actual whole-body contact certification.
No rejected shape is used as a seed, artificial stages not poses.
Secant predictor uses only two independently passing artificial stages;
compare it with the original projected harmonic predictor before solving.
Damped predictor ensemble and selectable material objective weight only.
Hard material, contact and owner acceptance checks are unchanged."""
from pathlib import Path
import numpy as np,json,hashlib,sys,os,time,importlib.util,itertools
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
H=lambda b:hashlib.sha256(b).hexdigest();R=Path('research/20270101-0800');O=Path('../grid0700');ts=time.time()
def load(name,p):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat','research/20261231-1000/component-material1000.py');g=mat.p.g;origGroups=g.grp.copy();g.grp=np.zeros_like(origGroups);h=3.;mode=sys.argv[1];assert mode in ['fixed','slide'];tag='lat135-full-weighted0900-'+mode
lo,n,node,ix=mat.p.grid(0,h,(0,0,0));Nfull=len(node);assert np.array_equal(ix,np.arange(len(g.X)))
F=g.F.copy()
occ,bound,proof=mat.o.occupancy(g.X0[ix],F,lo,n,h)
shape=tuple(n-1);cells=np.argwhere(occ);stride=np.array([n[1]*n[2],n[2],1]);start=cells@stride
aa=[];bb=[]
for perm in itertools.permutations(range(3)):
 a=start.copy();u=np.empty((len(start),3),int);v=u.copy()
 for ax in perm:u[:,ax]=a;v[:,ax]=a+stride[ax];a=a+stride[ax]
 aa.append(u);bb.append(v)
ga=np.concatenate(aa);gb=np.concatenate(bb);surf=np.tile(bound[tuple(cells.T)],6)
ss=np.ones(len(g.ids),bool)if mode=='fixed'else g.owners!=1;pin=g.ids[ss];po=g.owners[ss];assert len(pin)==(877 if mode=='fixed' else 839)
pj,pw=g.weights(g.X[pin],lo,n,h)
I=np.unique(np.r_[ga.ravel(),gb.ravel(),pj.ravel()]);N=len(I);ia=np.searchsorted(I,ga);ib=np.searchsorted(I,gb);pp=np.searchsorted(I,pj);assert np.array_equal(I[pp],pj)
support=np.unique(pp[pw>1e-14]);B=np.zeros((len(pin),len(support)))
for r in range(len(pin)):
 for j,w in zip(pp[r],pw[r]):
  if w>1e-14:B[r,np.searchsorted(support,j)]+=w
U,Sv,V0=np.linalg.svd(B,full_matrices=False);rank=int((Sv>Sv[0]*1e-11).sum());V=V0[:rank]
rig=g.rigs[135];rv={k:Rotation.from_quat(rig[nm]['q']).as_rotvec()for k,nm in [(1,'scapula'),(2,'humerus')]}
import gzip
ref=np.array(next(r['reference']for r in json.load(gzip.open('research/20270101-0700/lat135-common-reference0700.json.gz'))['rows']if r['mode']==mode))
def Rd(t):return (1-t)*np.eye(3)+t*ref
def target(t):
 dest=g.X[pin].copy()
 for k,nm in [(1,'scapula'),(2,'humerus')]:
  s=po==k;x=dest[s];a=np.asarray(rig[nm]['rest'])/g.S;b=np.asarray(rig[nm]['p'])/g.S
  if t==1:dest[s]=g.transform(x,k,rig)
  else:dest[s]=Rotation.from_rotvec(rv[k]*t).apply(x-a)+a+t*(b-a)
 d=(U[:,:rank].T@dest)/Sv[:rank,None];assert np.max(np.abs(B@(V.T@d)-dest))<5e-8
 return d,dest
def project(Y,d):
 Y=Y.copy();Y[support]+=V.T@(d-V@Y[support]);return Y
def gradproject(G):G[support]-=V.T@(V@G[support]);return G
t=0.;d,_=target(t);prev=project(node[I],d)
K=g.graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();mu=1e-6;fac=splu(K+diags(np.full(N,mu)))
Ct=np.zeros((N,len(V)));Ct[support]=V.T;P0=fac.solve(Ct);ch=cho_factor((V@P0[support]+(V@P0[support]).T)*.5)
diag=K.diagonal();scale=np.sqrt(np.median(diag[diag>0])/np.maximum(diag,1))
def lift(d):return P0@cho_solve(ch,d)
DG=load('dyn','research/20270101-0700/lat135-dynamic-slide-guard0700.py')
guards=[DG.DynamicGuard(g,g.ids[(g.owners==1)&(origGroups[g.ids]==k)],h,lo,n,20 if k==7 else 40)for k in [7,8]]if mode=='slide'else []
for r in guards:
 old=r.pj;r.pj=np.searchsorted(I,old);assert np.array_equal(I[r.pj],old)
BGsrc=Path('research/20270101-0700/lat135-bone-guard0700.py').read_text()
guides=[O/'joined-slide-forward-guard0730.json',O/'g0-hybrid-forward-guide0830.json']
boneGuards=[]
for path,group in zip(guides,[7,0]):
 assert path.exists();v=BGsrc.replace("path='../grid0700/g8-forward-guard-witness0700.json'if group==8 else '../grid0700/g7-original-forward-guard-witness0700.json'",f"path={str(path)!r}").replace("group=int(os.environ.get('QA_BONE_GROUP','8'))",f"group={group}").replace("for row in r['rows']:\n","for row in r['rows']:\n   if not row['rows']:continue\n")
 ns={};exec(compile(v,'full-chart-source-forward-guide','exec'),ns);bg=ns['BoneGuard'](g,lo,n,h)
 for row in bg.rows:
  old=row['pj'];row['pj']=np.searchsorted(I,old);assert np.array_equal(I[row['pj']],old)
 boneGuards.append(bg)
rs=load('recip','research/20270101-0800/lat135-reciprocal-proxy0800.py');recip=rs.Reciprocal(g,lo,n,h)
for r in recip.rows:
 old=r['j'];r['j']=np.searchsorted(I,old);assert np.array_equal(I[r['j']],old)
def forward(Y,t,grad=False):
 if grad:
  rr=[b.evaluate(Y,t,True)for b in boneGuards];return sum(q['severity']for q,_ in rr),sum(G for _,G in rr)
 rr=[b.evaluate(Y,t)for b in boneGuards];return dict(violations=sum(q['violations']for q in rr),uncertain=sum(q['uncertain']for q in rr),severity=sum(q['severity']for q in rr),separate=rr)
def sliding(Y,t,grad=False):
 if not guards:return (0.,np.zeros_like(Y))if grad else dict(patchGapCount=0,signedDepthCount=0,severity=0.)
 if grad:
  rr=[r.evaluate(Y,t,True)for r in guards];return sum(q['severity']for q,_ in rr),sum(G for _,G in rr)
 rr=[r.evaluate(Y,t)for r in guards];return dict(patchGapCount=sum(q['patchGapCount']for q in rr),signedDepthCount=sum(q['signedDepthCount']for q in rr),severity=sum(q['severity']for q in rr),separate=rr)
def metrics(Y,t):
 J=g.J(Y,ia,ib,h);q=mat.metrics(J,surf);D=Rd(t).T@J;e=np.linalg.eigvalsh((D+D.transpose(0,2,1))*.5)[:,0]
 return {**q,'localMonotoneMin':float(e.min()),'localMonotoneBadTets':int((e<.012).sum()),'localMonotoneSeverity':float(np.sum(np.maximum(.012-e,0)**2)),'boneGuard':forward(Y,t),'guard':sliding(Y,t),'reciprocalProxy':recip.evaluate(Y,t)}
def good(q):return not(q['badTets']or q['localMonotoneBadTets']or q['boneGuard']['violations']or q['boneGuard']['uncertain']or q['guard']['patchGapCount']or q['guard']['signedDepthCount'])
def key(q):return(q['negativeDetTets'],q['sumViolationSquared']+q['localMonotoneSeverity']+q['boneGuard']['severity']+q['guard']['severity'])
def hinge(v,L=.51,H=1.99):
 z=np.minimum(v-L,0)+np.maximum(v-H,0);return z*z,2*z
def pd(M):
 p0=M[:,0,0];p1=p0*M[:,1,1]-M[:,0,1]**2
 p2=p0*(M[:,1,1]*M[:,2,2]-M[:,1,2]**2)-M[:,0,1]*(M[:,0,1]*M[:,2,2]-M[:,0,2]*M[:,1,2])+M[:,0,2]*(M[:,0,1]*M[:,1,2]-M[:,0,2]*M[:,1,1])
 return (p0>1e-9)&(p1>1e-9)&(p2>1e-9)
def optimize(prev,t,prior=None,priorT=None,currentT=None):
 d,_=target(t);seed=project(prev+lift(d-V@prev[support]),d);q=metrics(seed,t)
 baseline=q;chosen='harmonic';cq=None
 if prior is not None:
  assert currentT is not None and priorT is not None and currentT>priorT and t>currentT
  # Only accepted prior and current fields; project exact next owner equation.
  ratio=(t-currentT)/(currentT-priorT)
  candidate=project(prev+(prev-prior)*ratio,d);cq=metrics(candidate,t)
  harmonic=seed.copy()
  for alpha in [.25,.5,.75,1.]:
   blended=project((1-alpha)*harmonic+alpha*candidate,d);bq=cq if alpha==1 else metrics(blended,t)
   if (good(bq) and not good(q)) or (good(bq)==good(q) and key(bq)<key(q)):
    seed,q=blended,bq;chosen='secant-'+str(alpha)
 print('PREDICT',mode,t,chosen,'baseline',baseline['badTets'],baseline['boneGuard']['violations'],baseline['guard']['patchGapCount'],baseline['guard']['signedDepthCount'],'secant',None if cq is None else [cq['badTets'],cq['boneGuard']['violations'],cq['guard']['patchGapCount'],cq['guard']['signedDepthCount']],flush=True)
 if good(q):return seed,q,0
 Rt=Rd(t);eye=np.eye(3);L=.51;U0=1.99
 def unpack(x):return project(seed+x.reshape(N,3)*scale[:,None],d)
 def obj(x):
  Y=unpack(x);J=g.J(Y,ia,ib,h);gr=J.transpose(0,2,1)@J;det=np.linalg.det(J);ok=pd(gr-L*L*eye)&pd(U0*U0*eye-gr)&(det>L+1e-8)&(det<U0-1e-8)
  cs=np.stack([np.cross(J[surf,:,1],J[surf,:,2]),np.cross(J[surf,:,2],J[surf,:,0]),np.cross(J[surf,:,0],J[surf,:,1])],axis=2);cg=cs.transpose(0,2,1)@cs;ok[surf]&=pd(cg-L*L*eye)&pd(U0*U0*eye-cg)
  use=~ok;loss=0.;GG=np.zeros_like(J)
  if use.any():
   A=J[use];u,s,v=np.linalg.svd(A,full_matrices=False);dt=det[use];bs=surf[use];l,ds=hinge(s);loss+=l.sum()
   amin=s[:,1]*s[:,2];amax=s[:,0]*s[:,1];l1,dl=hinge(amin);l2,dh=hinge(amax);dl*=bs;dh*=bs;loss+=(l1[bs]+l2[bs]).sum();ds[:,0]+=dh*s[:,1];ds[:,1]+=dh*s[:,0]+dl*s[:,2];ds[:,2]+=dl*s[:,1]
   C=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2);ld,dd=hinge(dt);loss+=ld.sum();GG[use]=(u*ds[:,None,:])@v+dd[:,None,None]*C
  D=Rt.T@J;D=(D+D.transpose(0,2,1))*.5;z=~pd(D-.035*eye)
  if z.any():
   ev,E=np.linalg.eigh(D[z]);r=np.minimum(ev-.035,0);loss+=np.sum(r*r);GG[z]+=Rt@((E*(2*r)[:,None,:])@E.transpose(0,2,1))
  materialWeight=float(os.getenv('QA_MATERIAL_WEIGHT','5'));assert materialWeight>=1;loss*=materialWeight;GG*=materialWeight
  edge=GG.transpose(0,2,1).reshape(-1,3)/h;G=np.stack([np.bincount(bb,weights=edge[:,k],minlength=N)-np.bincount(aa,weights=edge[:,k],minlength=N)for k in range(3)],1)
  diff=Y-seed;z=K@diff;reg=2e-7;loss+=reg*np.sum(diff*z)/(h*h);G+=2*reg*z/(h*h)
  bq,bG=forward(Y,t,True);loss+=100.*bq/(h*h);G+=100.*bG/(h*h)
  sq,sG=sliding(Y,t,True);loss+=40.*sq/(h*h);G+=40.*sG/(h*h)
  rq,rG=recip.evaluate(Y,t,True);rw=4.*t*t;loss+=rw*rq['severity']/(h*h);G+=rw*rG/(h*h)
  return float(loss),(gradproject(G)*scale[:,None]).ravel()
 best=seed;bestq=q;it=0
 class Stop(Exception):pass
 def cb(x):
  nonlocal best,bestq,it
  it+=1
  if it%5:return
  y=unpack(x);q=metrics(y,t)
  if key(q)<key(bestq):best,bestq=y,q
  if good(q):best,bestq=y,q;raise Stop
 try:
  opt=minimize(obj,np.zeros(N*3),jac=True,method='L-BFGS-B',callback=cb,options={'maxiter':int(os.getenv('QA_ITERS','1000')),'ftol':1e-13,'gtol':1e-7,'maxcor':15,'maxls':25})
  y=unpack(opt.x);q=metrics(y,t)
  if key(q)<key(bestq):best,bestq=y,q
 except Stop:pass
 if not good(bestq):
  # Record only failing material cell IDs and summarized guard counts, never
  # save rejected geometry as a resume state.
  J=g.J(best,ia,ib,h);sv=np.linalg.svd(J,compute_uv=False);dt=np.linalg.det(J);bad=(sv[:,-1]<.5)|(sv[:,0]>2)|(dt<.5)|(dt>2)|((sv[:,1]*sv[:,2]<.5)|(sv[:,0]*sv[:,1]>2))&surf
  witness=[dict(tet=int(k),sourceGridStart=int(ga[k,0]),singular=sv[k].tolist(),det=float(dt[k]),surface=bool(surf[k]))for k in np.flatnonzero(bad)[:40]]
  print('FAILED_WITNESS',mode,t,json.dumps({'material':witness,'boneViolations':bestq['boneGuard']['violations'],'boneUncertain':bestq['boneGuard']['uncertain'],'slideGap':bestq['guard']['patchGapCount'],'slideDepth':bestq['guard']['signedDepthCount']}),flush=True)
 return best,bestq,it
neutral=prev.copy();initial=metrics(prev,t);print('H3 exact source occupancy',proof['retainedMaterialOrAmbiguousCells'],len(ia),'active nodes',N,'full',Nfull,'pins',len(pin),'initial',initial,flush=True);assert good(initial)
f=O/(tag+'-scaffold.npz');mf=O/(tag+'-scaffold.json');hist=[];step=float(os.getenv('QA_STEP','.02'));prior=None;priorT=None
if os.getenv('QA_NESTED_RESUME'):
 z=np.load(f);q=json.load(open(mf));assert H(f.read_bytes())==q['fileSHA'] and q['guideSHAs']==[H(p.read_bytes())for p in guides] and q['reciprocalGuideSHA']==recip.sha and np.array_equal(z['activeNodes'],I) and np.array_equal(z['sourceIndices'],ix) and np.array_equal(z['n'],n);prev=z['activeField'];t=float(q['fraction']);assert H(prev.tobytes())==q['fieldSHA'] and good(metrics(prev,t)) and np.max(np.abs(V@prev[support]-target(t)[0]))<1e-8;hist=q['history'];step=min(step,q['lastStep']*1.5);print('RESUME H3 active',t,flush=True)
 if 'priorField' in z.files:
  prior=z['priorField'];priorT=float(q['priorFraction']);assert H(prior.tobytes())==q['priorFieldSHA'] and priorT<t and good(metrics(prior,priorT)) and np.max(np.abs(V@prior[support]-target(priorT)[0]))<1e-8
 elif os.getenv('QA_SECANT_PRIOR'):
  priorFile=Path(os.environ['QA_SECANT_PRIOR']);pq=json.load(open(priorFile.with_suffix('.json')));pz=np.load(priorFile);assert H(priorFile.read_bytes())==pq['fileSHA'] and pq['guideSHAs']==q['guideSHAs'] and pq['reciprocalGuideSHA']==q['reciprocalGuideSHA'] and np.array_equal(pz['activeNodes'],I) and np.array_equal(pz['sourceIndices'],ix)
  prior=pz['activeField'];priorT=float(pq['fraction']);assert H(prior.tobytes())==pq['fieldSHA'] and priorT<t and good(metrics(prior,priorT)) and np.max(np.abs(V@prior[support]-target(priorT)[0]))<1e-8
 elif t>0 and os.getenv('QA_SECANT_NEUTRAL'):
  prior=neutral;priorT=0.;assert good(metrics(prior,priorT)) and np.max(np.abs(V@prior[support]-target(priorT)[0]))<1e-8
def save():
 q=metrics(prev,t);assert good(q) and np.max(np.abs(V@prev[support]-target(t)[0]))<1e-8
 tmp=f.with_name(f.stem+'-tmp.npz');np.savez_compressed(tmp,lo=lo,n=n,activeNodes=I,activeField=prev,sourceIndices=ix,**({'priorField':prior} if prior is not None else {}));tmp.replace(f)
 b=dict(scope=__doc__,fraction=t,lastStep=step,guideSHAs=[H(p.read_bytes())for p in guides],reciprocalGuideSHA=recip.sha,fileSHA=H(f.read_bytes()),fieldSHA=H(prev.tobytes()),sourceGroups=list(range(9)),metrics=q,history=hist,occupancy=proof,priorFraction=priorT,priorFieldSHA=H(prior.tobytes()) if prior is not None else None,releaseReady=False);tmp=mf.with_suffix('.tmp');tmp.write_text(json.dumps(b,indent=2));tmp.replace(mf)
save()
while t<1-1e-12:
 nxt=min(t+step,1.);y,q,it=optimize(prev,nxt,prior,priorT,t);ok=good(q);hist.append(dict(t=nxt,step=step,accepted=ok,it=it,**q));print('NESTED ACTIVE',nxt,ok,'mat',q['badTets'],'localMono',q['localMonotoneBadTets'],'iter',it,'sec',round(time.time()-ts,1),flush=True)
 if ok:prior,priorT=prev,t;t=nxt;prev=y;save();step=min(float(os.getenv('QA_STEP','.02')),step*1.5)
 else:step=min(step,nxt-t)*.5
 if step<1/512 or time.time()-ts>float(os.getenv('QA_TIME_CAP','1050')):break
q=dict(scope=__doc__,group=0,mode=mode,sourceGroups=list(range(9)),angle=135,stepMm=h,reached=t,occupancy=proof,history=hist,final=metrics(prev,t),guideSHAs=[H(p.read_bytes())for p in guides],reciprocalGuideSHA=recip.sha,releaseReady=False)
if t==1:
 # Outside material is just interpolated accepted artificial H6 field; never
 # treat it as globally monotone at actual angle. All source uses active nodes.
 Y=node.copy();Y[I]=prev
 j,w=g.weights(g.X[ix],lo,n,h);assert np.isin(j[w>1e-14],I).all();pos=(np.einsum('ij,ijk->ik',w,Y[j])*g.S).astype('<f4');_,des=target(1);assert np.array_equal(pos[np.searchsorted(ix,pin)],(des*g.S).astype('<f4'))
 p=O/(tag+'.npz');np.savez_compressed(p,lo=lo,n=n,step=h,field=Y,sourceIndices=ix,position=pos,retained=occ,boundary=bound,referenceRotation=Rd(1));q.update(fileSHA=H(p.read_bytes()),fieldSHA=H(Y.tobytes()),positionSHA=H(pos.tobytes()),ambientGlobalMonotoneCertified=False)
 if mode=='slide':
  from types import SimpleNamespace
  gg=SimpleNamespace(**{k:getattr(g,k)for k in ['X','ids','owners','H','S','weights','transform','rigs']},grp=origGroups);sg=load('sg','research/20270101-0700/lat135-guard0700.py');os.environ['SLIDE_RESERVE_TIGHTEN']='.005';checks=[]
  for c in [7,8]:
   guard=sg.Guard(SimpleNamespace(g=gg,h=h,mode='slide'),c,SimpleNamespace(lo=lo,n=n),20 if c==7 else 40);checks.append({'group':c,**guard.measure(Y)})
  q['guardedProximity']=checks;q['guardedProximityPass']=all(not(x['patchGapCount']or x['signedDepthCount'])for x in checks)
(O/(tag+'.json')).write_text(json.dumps(q,indent=2))
