"""Joined LAT groups7+8 source-only strong-monotone ambient chart, separate from group0+9 and all other muscles at measured135°, original group0+9 seam preserved. No cross-group injectivity claim.
No extension to 171° (known global 2-Lipschitz pin contradiction). Preserve
original source true owner IDs and all material/plane-area bounds. A single
piecewise affine chart with positive symmetric part of R^T J on every
ambient tetra is sufficient for global injectivity on the rectangular
domain; exact dyadic certification is independent. Numerical homotopy
targets are optimizer scaffolding, not measured intermediate motion.
"""
from pathlib import Path
from types import SimpleNamespace
import numpy as np,importlib.util,sys,json,time,os
from scipy.sparse import diags,coo_matrix
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
def load(name,p):
 s=importlib.util.spec_from_file_location(name,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat','research/20261231-1000/component-material1000.py');p=mat.p;g=p.g;originalGroups=g.grp.copy();g.grp=np.where(originalGroups==8,7,originalGroups);O=Path('../grid0700');c=7
mode=sys.argv[1];h=float(sys.argv[2]);phase=tuple(map(int,sys.argv[3]));iters=int(sys.argv[4]);stepStart=float(sys.argv[5]);refFrac=float(sys.argv[6]);margin=float(os.environ.get('OPT_MARGIN','.005'));assert 0<margin<=.015;tag=f'joined78-135-bidirectional0800-{mode}-h{h:g}-p{"".join(map(str,phase))}-r{refFrac:g}-m{margin:g}';t0=time.time()
lo,n,node,ix,pin,po,support,V,d1,info=p.constraint(c,mode,h,phase,135);assert info['targetResidualMm']<5e-8
F=np.searchsorted(ix,g.F[g.grp[g.F[:,0]]==c]);occ,bound,proof=mat.o.occupancy(g.X0[ix],F,lo,n,h);ia,ib=g.tetra_edges(n);active=np.tile(occ.ravel(),6);surf=np.tile(bound.ravel(),6)[active];aa=ia.ravel();bb=ib.ravel()
N=len(node);Kmat=g.graph(ia[active],ib[active],N);Kall=g.graph(ia,ib,N)
aux=g.ids[(g.owners==1)&(g.grp[g.ids]==c)] if mode=='slide' else np.empty(0,int)
if len(aux):
 aj,aw=g.weights(g.X[aux],lo,n,h);AJ=coo_matrix((aw.ravel(),(np.repeat(np.arange(len(aj)),4),aj.ravel())),shape=(len(aj),N)).tocsr();ak=30.;Kaux=ak*(AJ.T@AJ)
else:ak=0.;AJ=None;Kaux=diags(np.zeros(N))
fac=splu(Kmat+.15*Kall+Kaux+diags(np.full(N,1e-6)))
Ct=np.zeros((N,len(V)));Ct[support]=V.T;P0=fac.solve(Ct);Sch=V@P0[support];sf=cho_factor((Sch+Sch.T)*.5)
def lift(d):return P0@cho_solve(sf,d)
Xpin=g.X[pin];pj,pw=g.weights(Xpin,lo,n,h);B=np.zeros((len(pin),len(support)))
for r in range(len(pin)):
 for i,w in zip(pj[r],pw[r]):
  if w>1e-14:B[r,np.searchsorted(support,i)]+=w
U,Sv,W=np.linalg.svd(B,full_matrices=False);rank=len(V);assert np.allclose(V,W[:rank],atol=1e-12,rtol=1e-12)
rig=g.rigs[135];rots={k:Rotation.from_quat(rig[key]['q']).as_rotvec()for k,key in [(1,'scapula'),(2,'humerus')]}
def transform(X,k,t):
 if k==0:return X.copy()
 key='scapula'if k==1 else'humerus';rr=rig[key];a=np.asarray(rr['rest'])/g.S;b=np.asarray(rr['p'])/g.S
 if t==1:return g.transform(X,k,rig)
 return Rotation.from_rotvec(rots[k]*t).apply(X-a)+a+t*(b-a)
def targets(t):
 dest=Xpin.copy()
 for k in [1,2]:dest[po==k]=transform(Xpin[po==k],k,t)
 d=(U[:,:rank].T@dest)/Sv[:rank,None]
 if t==1:assert np.abs(d-d1).max()<1e-8;d=d1.copy()
 assert np.abs(B@(V.T@d)-dest).max()<5e-8
 return d,dest
def project(Y,d):
 Y=Y.copy();Y[support]+=V.T@(d-V@Y[support]);return Y
def gradproject(G):G[support]-=V.T@(V@G[support]);return G
Ref=np.array(next(q['reference']for q in json.load(open(O/'lat135-joined78-reference0700.json'))['rows']if q['mode']==mode));assert np.linalg.det(Ref)>0
def R(t):return (1-t)*np.eye(3)+t*Ref
# Soft adherence to original uncertain scapular area during numerical homotopy
# helps sliding model remain in the anatomical proximity region. At actual
# endpoint require original independent signed-depth patch guard.
released=g.ids[(g.owners==1)&(g.grp[g.ids]==c)] if mode=='slide'else np.empty(0,int)
if len(released):sj,sw=g.weights(g.X[released],lo,n,h)
DG=load('dyn','research/20270101-0700/lat135-dynamic-slide-guard0700.py')
guards=[DG.DynamicGuard(g,g.ids[(g.owners==1)&(originalGroups[g.ids]==k)],h,lo,n,20 if k==7 else 40)for k in [7,8]] if len(released)else []
assert mode=='slide' and len(guards)==2
# Fresh source guide only; never import the rejected 135-degree joined field.
ledgerPath=O/'joined-slide-forward-guard0730.json';ledger=json.load(open(ledgerPath));assert ledger['sourceGroups']==[7,8] and ledger['mode']=='slide' and ledger['angle']==135 and [r['bone'] for r in ledger['rows']]==['scapula','humerus','T8','T11','R7','R8','R9','R10','R11']
BG=Path('research/20270101-0700/lat135-bone-guard0700.py').read_text();BG=BG.replace("path='../grid0700/g8-forward-guard-witness0700.json'if group==8 else '../grid0700/g7-original-forward-guard-witness0700.json'","path='../grid0700/joined-slide-forward-guard0730.json'").replace("group=int(os.environ.get('QA_BONE_GROUP','8'))","group=7")
BG=BG.replace("for row in r['rows']:\n","for row in r['rows']:\n   if not row['rows']:continue\n")
bns={};exec(compile(BG,'joined-dense-source-bone-guide','exec'),bns);boneGuard=bns['BoneGuard'](g,lo,n,h)
rs=load('recip','research/20270101-0800/lat135-reciprocal-proxy0800.py');reciprocal=rs.Reciprocal(g,lo,n,h)
def slide_soft(Y,t):
 if not guards:return 0.,np.zeros_like(Y)
 z=[v.evaluate(Y,t,True)for v in guards];return sum(q['severity']for q,_ in z),sum(G for _,G in z)
def monotone(J,t):
 B=R(t).T@J;S0=.5*(B+B.transpose(0,2,1));return np.linalg.eigvalsh(S0)[:,0]
def met(Y,t):
 J=g.J(Y,ia,ib,h);q=mat.metrics(J[active],surf);e=monotone(J,t);soft,_=slide_soft(Y,t)
 checks=[v.evaluate(Y,t)for v in guards];gg={k:sum(q[k]for q in checks)for k in ['patchGapCount','signedDepthCount','severity']};gg['separatePatches']=checks
 return {**q,'guard':gg,'boneGuard':boneGuard.evaluate(Y,t),'reciprocalProxy':reciprocal.evaluate(Y,t),'monotoneMin':float(e.min()),'monotoneBadTets':int((e<.012).sum()),'monotoneSeverity':float(np.sum(np.maximum(.012-e,0)**2)),'releasedRMSmm':float(np.sqrt(soft/max(len(released),1)))}
def good(q):return not(q['badTets']or q['monotoneBadTets']or q['guard']['patchGapCount']or q['guard']['signedDepthCount']or q['boneGuard']['violations']or q['boneGuard']['uncertain']or q['reciprocalProxy']['violations'])
def key(q):return(q['negativeDetTets'],q['monotoneBadTets']>0 or q['badTets']>0,q['sumViolationSquared']+q['monotoneSeverity']+q['guard']['severity']+q['boneGuard']['severity']+q['reciprocalProxy']['severity'],q['releasedRMSmm'])
def hinge(x,L=None,H=None):
 if L is None:L=.5+margin
 if H is None:H=2-margin
 z=np.minimum(x-L,0)+np.maximum(x-H,0);return z*z,2*z
def optimize(prev,t):
 d,dest=targets(t)
 deltaFree=fac.solve(ak*AJ.T@(transform(g.X[aux],1,t)-AJ@prev))if len(aux)else np.zeros_like(prev)
 seed=project(prev+deltaFree+lift(d-V@(prev+deltaFree)[support]),d);q=met(seed,t)
 if good(q)and(mode=='fixed'or q['releasedRMSmm']<.12):return seed,q,0
 Rt=R(t)
 def obj(x):
  Y=project(x.reshape(N,3),d);J=g.J(Y,ia,ib,h);A=J[active]
  # Fast interior screens avoid SVD/eigen gradient calls where the hinge
  # energy is rigorously zero within generous numerical margins.
  def pd(M):
   p0=M[:,0,0];p1=p0*M[:,1,1]-M[:,0,1]**2
   p2=M[:,0,0]*(M[:,1,1]*M[:,2,2]-M[:,1,2]**2)-M[:,0,1]*(M[:,0,1]*M[:,2,2]-M[:,0,2]*M[:,1,2])+M[:,0,2]*(M[:,0,1]*M[:,1,2]-M[:,0,2]*M[:,1,1])
   return (p0>1e-9)&(p1>1e-9)&(p2>1e-9)
  eye=np.eye(3);L=.5+margin;U0=2-margin;gr=A.transpose(0,2,1)@A
  det=np.linalg.det(A);ok=pd(gr-L*L*eye)&pd(U0*U0*eye-gr)&(det>L+1e-8)&(det<U0-1e-8)
  cs=np.stack([np.cross(A[surf,:,1],A[surf,:,2]),np.cross(A[surf,:,2],A[surf,:,0]),np.cross(A[surf,:,0],A[surf,:,1])],axis=2);cg=cs.transpose(0,2,1)@cs
  ok[surf]&=pd(cg-L*L*eye)&pd(U0*U0*eye-cg)
  use=~ok;loss=0.;dg=np.zeros_like(A)
  if use.any():
   a0=A[use];u,s,v=np.linalg.svd(a0,full_matrices=False);dt=det[use];bs=surf[use]
   l,ds=hinge(s);loss+=l.sum();amin=s[:,1]*s[:,2];amax=s[:,0]*s[:,1];l1,dl=hinge(amin);l2,dh=hinge(amax);dl*=bs;dh*=bs;loss+=(l1[bs]+l2[bs]).sum()
   ds[:,0]+=dh*s[:,1];ds[:,1]+=dh*s[:,0]+dl*s[:,2];ds[:,2]+=dl*s[:,1]
   z=(u*ds[:,None,:])@v;ld,dd=hinge(dt);loss+=ld.sum();C=np.stack([np.cross(a0[:,:,1],a0[:,:,2]),np.cross(a0[:,:,2],a0[:,:,0]),np.cross(a0[:,:,0],a0[:,:,1])],axis=2);dg[use]=z+dd[:,None,None]*C
  B=Rt.T@J;S0=.5*(B+B.transpose(0,2,1));Gm=~pd(S0-.035*eye);GG=np.zeros_like(J)
  if Gm.any():
   ev,E=np.linalg.eigh(S0[Gm]);err=np.minimum(ev-.035,0);loss+=np.sum(err*err);GG[Gm]=Rt@((E*(2*err)[:,None,:])@E.transpose(0,2,1))
  GG[active]+=dg
  edge=GG.transpose(0,2,1).reshape(-1,3)/h;G=np.stack([np.bincount(bb,weights=edge[:,k],minlength=N)-np.bincount(aa,weights=edge[:,k],minlength=N)for k in range(3)],1)
  # Small regularizer toward lifted previous field.
  diff=Y-seed;Kz=Kall@diff;reg=1e-7;loss+=reg*np.sum(diff*Kz)/(h*h);G+=2*reg*Kz/(h*h)
  val,grad=slide_soft(Y,t);ws=4.;loss+=ws*val/(h*h);G+=ws*grad/(h*h)
  bq,bG=boneGuard.evaluate(Y,t,True);bw=100.;loss+=bw*bq['severity']/(h*h);G+=bw*bG/(h*h)
  rq,rG=reciprocal.evaluate(Y,t,True);rw=100.;loss+=rw*rq['severity']/(h*h);G+=rw*rG/(h*h)
  return float(loss),gradproject(G).ravel()
 best=seed;bestq=q;it=0
 class Stop(Exception):pass
 def cb(x):
  nonlocal best,bestq,it
  it+=1
  if it%5:return
  y=project(x.reshape(N,3),d);r=met(y,t)
  if key(r)<key(bestq):best=y;bestq=r
  if good(r)and(mode=='fixed'or r['releasedRMSmm']<.12):best=y;bestq=r;raise Stop
 try:
  opt=minimize(obj,seed.ravel(),jac=True,method='L-BFGS-B',callback=cb,options={'maxiter':iters,'ftol':1e-13,'gtol':1e-7,'maxls':25,'maxcor':10})
  y=project(opt.x.reshape(N,3),d);r=met(y,t)
  if key(r)<key(bestq):best=y;bestq=r
 except Stop:pass
 return best,bestq,it
t=0.;prev=node.copy();step=stepStart;hist=[]
ck=O/(tag+'-scaffold.npz');cj=O/(tag+'-scaffold.json')
if os.environ.get('QA_RESUME'):
 q=json.load(open(cj));z=np.load(ck);assert q['reciprocalGuideSHA']==reciprocal.sha and q['guideSHA']==g.H(ledgerPath.read_bytes()) and g.H(ck.read_bytes())==q['fileSHA'] and g.H(z['field'].tobytes())==q['fieldSHA'] and not q['releaseReady'] and q['scope']=='Numerical optimizer scaffold only, never a measured pose or accepted body geometry.'
 assert np.array_equal(z['n'],n) and np.array_equal(z['lo'],lo) and np.array_equal(z['sourceIndices'],ix)
 t=float(q['fraction']);prev=z['field'].copy();d,des=targets(t);assert np.max(np.abs(V@prev[support]-d))<1e-8 and good(met(prev,t))
 hist=q['history'];step=min(stepStart,float(q['lastStep'])*1.5);print('RESUME',tag,t,flush=True)
if os.getenv('QA_CHECK_FORWARD_SEED') and not os.getenv('QA_RESUME'):
 old=O/'joined78-135-densebone0730-slide-h6-p110-r0.5-m0.01-scaffold.npz';om=json.load(open(old.with_suffix('.json')));z=np.load(old);assert g.H(old.read_bytes())==om['fileSHA'] and g.H(z['field'].tobytes())==om['fieldSHA'] and om['guideSHA']==g.H(ledgerPath.read_bytes());assert np.array_equal(z['lo'],lo)and np.array_equal(z['n'],n)and np.array_equal(z['sourceIndices'],ix)
 tt=float(om['fraction']);yy=z['field'];test=met(yy,tt);print('FORWARD SEED NEW RECIPROCAL SCREEN',tt,test['reciprocalProxy'],flush=True)
 if good(test) and np.max(np.abs(V@yy[support]-targets(tt)[0]))<1e-8:t=tt;prev=yy.copy();hist=[{'importedForwardSeedSHA':om['fileSHA'],'t':t,'accepted':True,**test}];print('INDEPENDENT ALL-PROXY SEED PASS',t,flush=True)
assert good(met(prev,t))
def checkpoint():
 # Never save failed optimizer stages as a resumable field.
 Z=met(prev,t);d,_=targets(t);assert good(Z) and np.max(np.abs(V@prev[support]-d))<1e-8
 tmp=ck.with_name(ck.stem+'-tmp.npz');np.savez_compressed(tmp,lo=lo,n=n,field=prev,sourceIndices=ix);tmp.replace(ck)
 cq=dict(scope='Numerical optimizer scaffold only, never a measured pose or accepted body geometry.',fraction=t,lastStep=step,group=c,mode=mode,h=h,phase=phase,refFrac=refFrac,margin=margin,metrics=Z,history=hist,fieldSHA=g.H(prev.tobytes()),fileSHA=g.H(ck.read_bytes()),guideSHA=g.H(ledgerPath.read_bytes()),reciprocalGuideSHA=reciprocal.sha,releaseReady=False)
 tmp=cj.with_suffix('.tmp');tmp.write_text(json.dumps(cq,indent=2));tmp.replace(cj)
while t<1-1e-12:
 nxt=min(t+step,1.);Y,q,it=optimize(prev,nxt);ok=good(q);hist.append({'t':nxt,'step':step,'accepted':ok,'iterations':it,**q});print(tag,'t',round(nxt,5),'ok',ok,'matbad',q['badTets'],'monobad',q['monotoneBadTets'],'minMono',round(q['monotoneMin'],5),'slideRMS',round(q['releasedRMSmm'],3),'iter',it,'sec',round(time.time()-t0,1),flush=True)
 if ok:prev=Y;t=nxt;checkpoint();step=min(stepStart,step*1.5)
 else:
  step=min(step,nxt-t)*.5
  if step<1/256:break
 if time.time()-t0>float(os.environ.get('QA_TIME_CAP','700')):print('Numerical time cap reached',flush=True);break
q={'scope':__doc__,'angle':135,'group':c,'sourceGroups':[7,8],'arbitraryReference':Ref.tolist(),'mode':mode,'h':h,'phase':phase,'refFrac':refFrac,'reached':t,'pinConstraint':info,'occupancy':proof,'materialTets':int(active.sum()),'ambientTets':len(ia),'final':met(prev,t),'history':hist,'seconds':time.time()-t0,'guideSHA':g.H(ledgerPath.read_bytes()),'reciprocalGuideSHA':reciprocal.sha,'releaseReady':False}
if t==1:
 _,des=targets(1);j,w=g.weights(g.X[ix],lo,n,h);pos=(np.einsum('ij,ijk->ik',w,prev[j])*g.S).astype('<f4');assert np.array_equal(pos[np.searchsorted(ix,pin)],(des*g.S).astype('<f4'))
 f=O/(tag+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=prev,sourceIndices=ix,position=pos,retained=occ,boundary=bound,referenceRotation=R(1));q['fieldSHA']=g.H(prev.tobytes());q['fileSHA']=g.H(f.read_bytes());q['positionSHA']=g.H(pos.tobytes())
 if mode=='slide':
  gp=SimpleNamespace(**{k:getattr(g,k)for k in ['X','ids','owners','H','S','weights','transform','rigs']},grp=originalGroups);sg=load('sg','research/20270101-0700/lat135-guard0700.py');os.environ['SLIDE_RESERVE_TIGHTEN']='.005';checks=[]
  for c in [7,8]:
   guard=sg.Guard(SimpleNamespace(g=gp,h=h,mode='slide'),c,SimpleNamespace(lo=lo,n=n),20 if c==7 else 40);r=guard.measure(prev);checks.append({'group':c,**r})
  q['guardedProximity']=checks;q['guardedProximityPass']=all(not(x['patchGapCount']or x['signedDepthCount'])for x in checks)
(O/(tag+'.json')).write_text(json.dumps(q,indent=2));print(tag,'DONE',t,q['seconds'],flush=True)
