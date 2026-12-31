"""Research alternative: refine the same accepted H6 joined sliding 7+8 artificial
chart to nested H3; retain exactly the original source groups7+8
and 238 common true owners, every source face and
conservative material AABB. Optimize only nodes incident to retained
material/surface tets; preserve the .5..2 volume/singular/all-plane
area gates and positive local monotone direction on every retained
tet. The empty-domain global monotonicity proof does NOT transfer
after active-node changes; independent exact interior/global
injectivity, boundary self/cross, bones, all 17 visible muscles and
physical-device checks are required. This is not relaxed release QA.
No rejected pose is used as a seed; artificial fractions are not poses."""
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
mat=load('mat','research/20261231-1000/component-material1000.py');g=mat.p.g;originalGroups=g.grp.copy();g.grp=np.where(g.grp==8,7,g.grp);h=3.;tag='lat135-h3-joined-bidirectional-priority0830'
# Freeze exact accepted artificial H6 seed (not mutable ongoing source scaffold).
coarse=O/'joined-dense-h6-seed0800.npz';meta=O/'joined-dense-h6-seed0800.json'
if not coarse.exists():
 src=O/'joined78-135-densebone0730-slide-h6-p110-r0.5-m0.01-scaffold.npz';q=json.load(open(src.with_suffix('.json')));b=src.read_bytes();assert H(b)==q['fileSHA'] and not q['metrics']['badTets'] and not q['metrics']['monotoneBadTets'];coarse.write_bytes(b);meta.write_text(json.dumps(q,indent=2))
c0=np.load(coarse);cq=json.load(open(meta));assert H(coarse.read_bytes())==cq['fileSHA'] and H(c0['field'].tobytes())==cq['fieldSHA']
lo=c0['lo'];cn=c0['n'];n=(cn-1)*2+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;Nfull=len(node)
ix=np.flatnonzero(g.grp==7);assert np.array_equal(ix,c0['sourceIndices'])
F=np.searchsorted(ix,g.F[np.isin(g.F[:,0],ix)]);assert np.array_equal(ix[F],g.F[np.isin(g.F[:,0],ix)])
occ,bound,proof=mat.o.occupancy(g.X0[ix],F,lo,n,h)
shape=tuple(n-1);cells=np.argwhere(occ);stride=np.array([n[1]*n[2],n[2],1]);start=cells@stride
aa=[];bb=[]
for perm in itertools.permutations(range(3)):
 a=start.copy();u=np.empty((len(start),3),int);v=u.copy()
 for ax in perm:u[:,ax]=a;v[:,ax]=a+stride[ax];a=a+stride[ax]
 aa.append(u);bb.append(v)
ga=np.concatenate(aa);gb=np.concatenate(bb);surf=np.tile(bound[tuple(cells.T)],6)
ss=(g.grp[g.ids]==7)&(g.owners!=1);pin=g.ids[ss];po=g.owners[ss];assert len(pin)==238 and not (po==1).any()
pj,pw=g.weights(g.X[pin],lo,n,h)
I=np.unique(np.r_[ga.ravel(),gb.ravel(),pj.ravel()]);N=len(I);ia=np.searchsorted(I,ga);ib=np.searchsorted(I,gb);pp=np.searchsorted(I,pj);assert np.array_equal(I[pp],pj)
support=np.unique(pp[pw>1e-14]);B=np.zeros((len(pin),len(support)))
for r in range(len(pin)):
 for j,w in zip(pp[r],pw[r]):
  if w>1e-14:B[r,np.searchsorted(support,j)]+=w
U,Sv,V0=np.linalg.svd(B,full_matrices=False);rank=int((Sv>Sv[0]*1e-11).sum());V=V0[:rank]
rig=g.rigs[135];rv=Rotation.from_quat(rig['humerus']['q']).as_rotvec();a=np.asarray(rig['humerus']['rest'])/g.S;b=np.asarray(rig['humerus']['p'])/g.S
ref=np.array(next(q['reference']for q in json.load(open(O/'lat135-joined78-reference0700.json'))['rows']if q['mode']=='slide'))
def Rd(t):return (1-t)*np.eye(3)+t*ref
def target(t):
 dest=g.X[pin].copy();s=po==2;x=dest[s]
 if t==1:dest[s]=g.transform(x,2,rig)
 else:dest[s]=Rotation.from_rotvec(rv*t).apply(x-a)+a+t*(b-a)
 d=(U[:,:rank].T@dest)/Sv[:rank,None];assert np.max(np.abs(B@(V.T@d)-dest))<5e-8
 return d,dest
def project(Y,d):
 Y=Y.copy();Y[support]+=V.T@(d-V@Y[support]);return Y
def gradproject(G):G[support]-=V.T@(V@G[support]);return G
# Lift H6 accepted artificial field through the identical Freudenthal
# diagonal, exact nested source cells (fine tetra's four vertices fall
# within a single coarse tetra; independently check containment).
j,w=g.weights(node[I],lo,cn,6.);coarseY=np.einsum('ij,ijk->ik',w,c0['field'][j]);t=float(cq['fraction']);d,_=target(t);prev=project(coarseY,d)
# Check nested source tetra criterion without relying on cell center:
# each fine tetra lies in one coarse ordered tetra. At boundary ties, the
# midpoint gives deterministic ordering and all four vertices are verified.
fineCell=cells//2
for k,perm in enumerate(itertools.permutations(range(3))):
 ids=ga[k*len(cells):(k+1)*len(cells)];last=gb[k*len(cells):(k+1)*len(cells),perm[-1]]
 vv=node[np.c_[ids[:,perm[0]],ids[:,perm[1]],ids[:,perm[2]],last]]
 u=vv/6-lo/6-fineCell[:,None,:];order=np.argsort(-u.mean(1),axis=1,kind='stable');z=np.take_along_axis(u,order[:,None,:],axis=2);assert np.min(u)>=-1e-10 and np.max(u)<=1+1e-10 and np.min(z[:,:,:-1]-z[:,:,1:])>=-1e-10
K=g.graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();mu=1e-6;fac=splu(K+diags(np.full(N,mu)))
Ct=np.zeros((N,len(V)));Ct[support]=V.T;P0=fac.solve(Ct);ch=cho_factor((V@P0[support]+(V@P0[support]).T)*.5)
diag=K.diagonal();scale=np.sqrt(np.median(diag[diag>0])/np.maximum(diag,1))
def lift(d):return P0@cho_solve(ch,d)
DG=load('dyn','research/20270101-0700/lat135-dynamic-slide-guard0700.py')
guards=[DG.DynamicGuard(g,g.ids[(g.owners==1)&(originalGroups[g.ids]==k)],h,lo,n,20 if k==7 else 40)for k in [7,8]]
for r in guards:
 old=r.pj;r.pj=np.searchsorted(I,old);assert np.array_equal(I[r.pj],old)
BG=Path('research/20270101-0700/lat135-bone-guard0700.py').read_text().replace("path='../grid0700/g8-forward-guard-witness0700.json'if group==8 else '../grid0700/g7-original-forward-guard-witness0700.json'","path='../grid0700/joined-slide-forward-guard0730.json'").replace("group=int(os.environ.get('QA_BONE_GROUP','8'))","group=7").replace("for row in r['rows']:\n","for row in r['rows']:\n   if not row['rows']:continue\n")
bns={};exec(compile(BG,'dense-forward-guide-H3','exec'),bns);bg=bns['BoneGuard'](g,lo,n,h)
for row in bg.rows:
 old=row['pj'];row['pj']=np.searchsorted(I,old);assert np.array_equal(I[row['pj']],old)
def sliding(Y,t,withgrad=False):
 if withgrad:
  rr=[r.evaluate(Y,t,True)for r in guards];return sum(q['severity']for q,_ in rr),sum(G for _,G in rr)
 rr=[r.evaluate(Y,t)for r in guards];return dict(patchGapCount=sum(q['patchGapCount']for q in rr),signedDepthCount=sum(q['signedDepthCount']for q in rr),severity=sum(q['severity']for q in rr),separatePatches=rr)
rs=load('recip','research/20270101-0800/lat135-reciprocal-proxy0800.py')
recip=rs.Reciprocal(g,lo,n,h)
sf=O/'h3-forward-seed0800.npz';sm=json.load(open(sf.with_suffix('.json')));sz=np.load(sf);assert H(sf.read_bytes())==sm['fileSHA'] and H(sz['activeField'].tobytes())==sm['fieldSHA'] and np.array_equal(sz['activeNodes'],I) and np.array_equal(sz['sourceIndices'],ix);t0=float(sm['fraction']);Y0=sz['activeField'];assert 0<t0<1
# The same actual reciprocal limit = original reserve + .085 mm. At
# numerical t0, activate this new proxy from existing source projection;
# interpolate only the proxy bound, not any actual contact threshold.
for r in recip.rows:
 old=r['j'];r['j']=np.searchsorted(I,old);assert np.array_equal(I[r['j']],old)
 R0=Rotation.from_rotvec(r['rv']*t0);B0=R0.apply(r['B']-r['a'])+r['a']+t0*(r['b']-r['a']);n0=R0.apply(r['normal']);Pseed=np.einsum('ij,ijk->ik',r['w'],Y0[r['j']]);v=np.einsum('ij,ij->i',Pseed-B0,n0);r['activationBase']=np.maximum(v,r['limit'])
def reciprocal(Y,t,grad=False):
 G=np.zeros_like(Y);severity=0.;count=0;rows={};a0=max(0,min(1,(t-t0)/(1-t0)))
 for r in recip.rows:
  P=np.einsum('ij,ijk->ik',r['w'],Y[r['j']]);rot=Rotation.from_rotvec(r['rv']*t);B=rot.apply(r['B']-r['a'])+r['a']+t*(r['b']-r['a']);n=rot.apply(r['normal']);lim=(1-a0)*r['activationBase']+a0*r['limit'];v=np.einsum('ij,ij->i',P-B,n);e=np.maximum(v-lim,0);c=int((e>1e-5).sum());count+=c;severity+=float(e@e);rows[r['bone']]=dict(points=len(e),violations=c,maxExcessMm=float(e.max(initial=0)))
  if grad:
   a=r['w'][:,:,None]*(2*e[:,None]*n)[:,None,:];G+=np.stack([np.bincount(r['j'].ravel(),weights=a[:,:,i].ravel(),minlength=len(Y))for i in range(3)],1)
 q=dict(violations=count,severity=severity,activation=a0,rows=rows)
 return (q,G)if grad else q
def metrics(Y,t):
 J=g.J(Y,ia,ib,h);q=mat.metrics(J,surf);D=Rd(t).T@J;e=np.linalg.eigvalsh((D+D.transpose(0,2,1))*.5)[:,0]
 return {**q,'localMonotoneMin':float(e.min()),'localMonotoneBadTets':int((e<.012).sum()),'localMonotoneSeverity':float(np.sum(np.maximum(.012-e,0)**2)),'boneGuard':bg.evaluate(Y,t),'guard':sliding(Y,t),'reciprocalProxy':reciprocal(Y,t)}
def good(q):return not(q['badTets']or q['localMonotoneBadTets']or q['boneGuard']['violations']or q['boneGuard']['uncertain']or q['guard']['patchGapCount']or q['guard']['signedDepthCount']or q['reciprocalProxy']['violations'])
def key(q):return(q['negativeDetTets'],q['sumViolationSquared']+q['localMonotoneSeverity']+q['boneGuard']['severity']+q['guard']['severity']+q['reciprocalProxy']['severity'])
def hinge(v,L=.51,H=1.99):
 z=np.minimum(v-L,0)+np.maximum(v-H,0);critical=np.minimum(v-.501,0)+np.maximum(v-1.999,0);return z*z+100*critical*critical,2*z+200*critical
def pd(M):
 p0=M[:,0,0];p1=p0*M[:,1,1]-M[:,0,1]**2
 p2=p0*(M[:,1,1]*M[:,2,2]-M[:,1,2]**2)-M[:,0,1]*(M[:,0,1]*M[:,2,2]-M[:,0,2]*M[:,1,2])+M[:,0,2]*(M[:,0,1]*M[:,1,2]-M[:,0,2]*M[:,1,1])
 return (p0>1e-9)&(p1>1e-9)&(p2>1e-9)
def optimize(prev,t):
 d,_=target(t);seed=project(prev+lift(d-V@prev[support]),d);q=metrics(seed,t)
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
  edge=GG.transpose(0,2,1).reshape(-1,3)/h;G=np.stack([np.bincount(bb,weights=edge[:,k],minlength=N)-np.bincount(aa,weights=edge[:,k],minlength=N)for k in range(3)],1)
  diff=Y-seed;z=K@diff;reg=2e-7;loss+=reg*np.sum(diff*z)/(h*h);G+=2*reg*z/(h*h)
  bq,bG=bg.evaluate(Y,t,True);loss+=100.*bq['severity']/(h*h);G+=100.*bG/(h*h)
  val,sG=sliding(Y,t,True);loss+=40.*val/(h*h);G+=40.*sG/(h*h)
  rq,rG=reciprocal(Y,t,True);loss+=100.*rq['severity']/(h*h);G+=100.*rG/(h*h)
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
 return best,bestq,it
t=t0;prev=Y0.copy();assert good(metrics(prev,t)) and np.max(abs(V@prev[support]-target(t)[0]))<1e-8
initial=metrics(prev,t);print('H3 exact source occupancy',proof['retainedMaterialOrAmbiguousCells'],len(ia),'active nodes',N,'full',Nfull,'pins',len(pin),'initial',initial,flush=True);assert good(initial)
f=O/(tag+'-scaffold.npz');mf=O/(tag+'-scaffold.json');hist=[];step=float(os.getenv('QA_STEP','.02'))
if os.getenv('QA_NESTED_RESUME'):
 z=np.load(f);q=json.load(open(mf));assert q['activationSeedSHA']==sm['fileSHA'] and q['reciprocalGuideSHA']==recip.sha and H(f.read_bytes())==q['fileSHA'] and q['seedFileSHA']==cq['fileSHA'] and np.array_equal(z['activeNodes'],I) and np.array_equal(z['sourceIndices'],ix) and np.array_equal(z['n'],n);prev=z['activeField'];t=float(q['fraction']);assert H(prev.tobytes())==q['fieldSHA'] and good(metrics(prev,t)) and np.max(np.abs(V@prev[support]-target(t)[0]))<1e-8;hist=q['history'];step=min(step,q['lastStep']*1.5);print('RESUME H3 active',t,flush=True)
def save():
 q=metrics(prev,t);assert good(q) and np.max(np.abs(V@prev[support]-target(t)[0]))<1e-8
 tmp=f.with_name(f.stem+'-tmp.npz');np.savez_compressed(tmp,lo=lo,n=n,activeNodes=I,activeField=prev,sourceIndices=ix);tmp.replace(f)
 b=dict(scope=__doc__,fraction=t,lastStep=step,seedFileSHA=cq['fileSHA'],seedFieldSHA=cq['fieldSHA'],fileSHA=H(f.read_bytes()),fieldSHA=H(prev.tobytes()),sourceGroups=[7,8],metrics=q,history=hist,occupancy=proof,guideSHA=H((O/'joined-slide-forward-guard0730.json').read_bytes()),activationSeedSHA=sm['fileSHA'],activationSeedFraction=t0,reciprocalGuideSHA=recip.sha,releaseReady=False);tmp=mf.with_suffix('.tmp');tmp.write_text(json.dumps(b,indent=2));tmp.replace(mf)
save()
while t<1-1e-12:
 nxt=min(t+step,1.);y,q,it=optimize(prev,nxt);ok=good(q);hist.append(dict(t=nxt,step=step,accepted=ok,it=it,**q));print('NESTED ACTIVE',nxt,ok,'mat',q['badTets'],'localMono',q['localMonotoneBadTets'],'iter',it,'sec',round(time.time()-ts,1),flush=True)
 if ok:t=nxt;prev=y;save();step=min(float(os.getenv('QA_STEP','.02')),step*1.5)
 else:step=min(step,nxt-t)*.5
 if step<1/512 or time.time()-ts>float(os.getenv('QA_TIME_CAP','1050')):break
q=dict(scope=__doc__,group=7,mode='slide',sourceGroups=[7,8],angle=135,stepMm=h,reached=t,occupancy=proof,history=hist,final=metrics(prev,t),seedFileSHA=cq['fileSHA'],releaseReady=False)
if t==1:
 # Outside material is just interpolated accepted artificial H6 field; never
 # treat it as globally monotone at actual angle. All source uses active nodes.
 J,W=g.weights(node,lo,cn,6.);Y=np.einsum('ij,ijk->ik',W,c0['field'][J]);Y[I]=prev
 j,w=g.weights(g.X[ix],lo,n,h);assert np.isin(j[w>1e-14],I).all();pos=(np.einsum('ij,ijk->ik',w,Y[j])*g.S).astype('<f4');_,des=target(1);assert np.array_equal(pos[np.searchsorted(ix,pin)],(des*g.S).astype('<f4'))
 p=O/(tag+'.npz');np.savez_compressed(p,lo=lo,n=n,step=h,field=Y,sourceIndices=ix,position=pos,retained=occ,boundary=bound,referenceRotation=Rd(1));q.update(fileSHA=H(p.read_bytes()),fieldSHA=H(Y.tobytes()),positionSHA=H(pos.tobytes()),ambientGlobalMonotoneCertified=False)
 from types import SimpleNamespace
 gg=SimpleNamespace(**{k:getattr(g,k)for k in ['X','ids','owners','H','S','weights','transform','rigs']},grp=originalGroups);sg=load('sg','research/20270101-0700/lat135-guard0700.py');os.environ['SLIDE_RESERVE_TIGHTEN']='.005';checks=[]
 for c in [7,8]:
  guard=sg.Guard(SimpleNamespace(g=gg,h=h,mode='slide'),c,SimpleNamespace(lo=lo,n=n),20 if c==7 else 40);rec=guard.measure(Y);checks.append({'group':c,**rec})
 q['guardedProximity']=checks;q['guardedProximityPass']=all(not(x['patchGapCount']or x['signedDepthCount'])for x in checks)
(O/(tag+'.json')).write_text(json.dumps(q,indent=2))
