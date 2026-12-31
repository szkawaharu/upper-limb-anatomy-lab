"""Nested active H3 fixed coupled alternative. Import only the exact
passing H6 coupled artificial stage, independently recheck material,
local monotone, all selected bone guards and complete selected-parent
H3 cut polygon separation. Active material chart no ambient-global
claim: exact retained domain pair proof and every original source
boundary/cross/bone/other-muscle check remain mandatory. No failed
pose is used as seed, no new owner, no release."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,os,time,importlib.util,itertools
from fractions import Fraction as Q
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
H=lambda b:hashlib.sha256(b).hexdigest();G=Path('../grid0700');R=Path('research/20270101-0800');ts=time.time()
cpath=G/'coupled-h6-seed0800.npz';cm=G/'coupled-h6-seed0800.json';coarse=np.load(cpath);meta=json.load(open(cm));assert H(cpath.read_bytes())==meta['fileSHA'] and all(not(x['badTets']or x['monotoneBadTets']or x['boneGuard']['violations']or x['boneGuard']['uncertain'])for x in meta['metrics']['groups']) and not meta['metrics']['cross']['violations']
# Reuse the tested nested-H3 material objective in independent namespaces.
src=(R/'lat135-g0-nested-active0800.py').read_text();src=src[src.index('from pathlib'):src.index('initial=metrics(prev,t)')]
i=src.index('# Freeze exact accepted artificial H6 seed');j=src.index('lo=c0[\'lo\']',i)
src=src[:i]+"""c0=dict(lo=coarse['lo'+str(c)],n=coarse['n'+str(c)],field=coarse['field'+str(c)],sourceIndices=coarse['sourceIndices'+str(c)]);cq=meta
assert H(c0['field'].tobytes())==meta['fieldSHAs'][side]
"""+src[j:]
src=src.replace("return z*z,2*z","critical=np.minimum(v-.501,0)+np.maximum(v-1.999,0);return z*z+100*critical*critical,2*z+200*critical")
src=src.replace("ix=np.flatnonzero(g.grp<=6);orig=np.flatnonzero(g.grp==0);assert np.array_equal(orig,c0['sourceIndices']) and len(ix)==len(orig)+31","ix=np.flatnonzero(g.grp==c);assert np.array_equal(ix,c0['sourceIndices'])")
src=src.replace("ss=g.grp[g.ids]==0;pin=g.ids[ss];po=g.owners[ss];assert len(pin)==601 and not (po==1).any()","ss=g.grp[g.ids]==c;pin=g.ids[ss];po=g.owners[ss]")
i=src.index("rig=g.rigs[135];rv=");j=src.index('def project(Y,d):',i)
src=src[:i]+"""rig=g.rigs[135];rv={k:Rotation.from_quat(rig[nm]['q']).as_rotvec()for k,nm in [(1,'scapula'),(2,'humerus')]}
def Rd(t):return Rotation.from_rotvec(rv[2]*refFrac*t).as_matrix()
def target(t):
 dest=g.X[pin].copy()
 for k,nm in [(1,'scapula'),(2,'humerus')]:
  s=po==k;x=dest[s];a=np.asarray(rig[nm]['rest'])/g.S;b=np.asarray(rig[nm]['p'])/g.S
  if t==1:dest[s]=g.transform(x,k,rig)
  else:dest[s]=Rotation.from_rotvec(rv[k]*t).apply(x-a)+a+t*(b-a)
 d=(U[:,:rank].T@dest)/Sv[:rank,None];assert np.max(np.abs(B@(V.T@d)-dest))<5e-8
 return d,dest
"""+src[j:]
a="def metrics(Y,t):";assert a in src
src=src.replace(a,"""os.environ['QA_BONE_GROUP']=str(c)
BG=load('bg','research/20270101-0700/lat135-bone-guard0700.py');bg=BG.BoneGuard(g,lo,n,h)
for row in bg.rows:
 old=row['pj'];pp=np.searchsorted(I,old);assert np.array_equal(I[pp],old);row['pj']=pp
"""+a)
src=src.replace("'localMonotoneSeverity':float(np.sum(np.maximum(.012-e,0)**2))}","'localMonotoneSeverity':float(np.sum(np.maximum(.012-e,0)**2)),'boneGuard':bg.evaluate(Y,t)}")
src=src.replace("not(q['badTets']or q['localMonotoneBadTets'])","not(q['badTets']or q['localMonotoneBadTets']or q['boneGuard']['violations']or q['boneGuard']['uncertain'])")
src=src.replace("def optimize(prev,t):","def prepare(prev,t):").replace(" if good(q):return seed,q,0\n","")
src=src.replace("return float(loss),(gradproject(G)*scale[:,None]).ravel()","bq,bG=bg.evaluate(Y,t,True);loss+=100.*bq['severity']/(h*h);G+=100.*bG/(h*h)\n  return float(loss),(gradproject(G)*scale[:,None]).ravel()")
src=src[:src.index(' best=seed;bestq=q;it=0')]+' return seed,d,obj,unpack\n'
ns=[]
for c,rf in [(7,.5),(8,.6)]:
 d={'__name__':'h3_component'+str(c),'__file__':str(R/'lat135-h3-coupled-fixed0800.py'),'coarse':coarse,'meta':meta,'c':c,'side':c-7,'refFrac':rf};exec(compile(src,'nested-active-component-'+str(c),'exec'),d);ns.append(d)
g=ns[0]['g'];L=json.load(gzip.open('research/20270101-0730/lat135-cross-separator-ledger0730.json.gz'));assert L['sourceSHA']==H(g.X0.tobytes());ledger=L['rows']['fixed']['separatorRows'];P=len(ledger)
# Exact rational H3 polygon cuts for selected *source* parents only;
# their union vertices suffice for extrema of piecewise affine chart.
code=Path('research/20261231-1000/partition16-1000.py').read_text()
defs=code[code.index('def add(a,b)'):code.index('# Classification of whole uncut triangles')]
defs+=code[code.index('def partitions(pts,poly):'):code.index('start=time.time()\nfor fid,ids')]
parts=[];cutProof=[]
for side,d in enumerate(ns):
 env=dict(Q=Q,itertools=itertools,lru_cache=__import__('functools').lru_cache,X=g.X0,lo=tuple(Q.from_float(float(x))for x in d['lo']),h=Q(3),n=tuple(map(int,d['n'])),S=Q(111,20000));env['hi']=tuple(env['lo'][j]+env['h']*(env['n'][j]-1)for j in range(3))
 exec(compile(defs,'selected-exact-source-polygon-cut','exec'),env);cache={};chosen=sorted({r['parents'][side]for r in ledger})
 for p in chosen:
  v=g.F[p];assert np.all(g.grp[v]==side+7);pts=tuple(env['src'](int(i))for i in v);A=env['area'](*pts);assert any(A)
  polys=env['partitions'](pts,list(pts));assert polys and all(k is not None for _,k,o in polys);total=(Q(0),Q(0),Q(0));qq=set()
  for poly,k,o in polys:
   for j in range(1,len(poly)-1):total=env['add'](total,env['area'](poly[0],poly[j],poly[j+1]))
   qq.update(poly)
  assert total==A
  pts64=np.array([[float(v)for v in x]for x in sorted(qq)]);j,w=g.weights(pts64,d['lo'],d['n'],3.);ii=np.searchsorted(d['I'],j);assert np.array_equal(d['I'][ii],j);cache[p]=(ii,w)
 J=[];W=[];idx=[];starts=[];k=0
 for i,r in enumerate(ledger):
  j,w=cache[r['parents'][side]];starts.append(k);J.append(j);W.append(w);idx.append(np.full(len(j),i,int));k+=len(j)
 parts.append((np.concatenate(J),np.concatenate(W),np.concatenate(idx),np.array(starts,int)));cutProof.append(dict(component=side+7,selectedOriginalParents=len(chosen),sourcePolygonAreaExact=True,selectedPairVertices=k,sourceGroupSHA=H(d['ix'].tobytes())))
print('H3 coupled selected exact cuts',cutProof,flush=True)
owners=[0,1,2];s=np.isin(g.grp[g.ids],[7,8]);pp=g.ids[s];oo=g.owners[s];trees={k:cKDTree(g.X[pp[oo==k]])for k in owners};rv={0:np.zeros(3),1:Rotation.from_quat(g.rigs[135]['scapula']['q']).as_rotvec(),2:Rotation.from_quat(g.rigs[135]['humerus']['q']).as_rotvec()}
n0=np.array([r['unitAxis']for r in ledger]);marg=np.minimum(.02,.1*np.array([r['sourceGapMm']for r in ledger]));cent=np.array([g.X[g.F[np.array(r['parents'])]].mean((0,1)) for r in ledger]);dist=np.column_stack([trees[k].query(cent)[0]for k in owners]);w=1/(dist+1)**2;w/=w.sum(1)[:,None];V=w@np.array([rv[k]for k in owners])
def cross(Y,t,grad=False):
 normal=Rotation.from_rotvec(V*t).apply(n0);proj=[np.einsum('ij,ij->i',np.einsum('ij,ijk->ik',w,y[j]),normal[i])for y,(j,w,i,ss)in zip(Y,parts)]
 a,b=proj;ma=np.maximum.reduceat(a,parts[0][3]);mb=np.minimum.reduceat(b,parts[1][3]);gap=mb-ma;err=np.maximum(marg-gap,0);q=dict(violations=int((err>1e-6).sum()),severity=float(err@err),minGapMm=float(gap.min()),maxShortfallMm=float(err.max(initial=0)),pairs=P)
 if not grad:return q
 G=[]
 for y,(j,w,i,ss),p,x,sg in zip(Y,parts,proj,[ma,mb],[1,-1]):
  mask=np.abs(p-x[i])<1e-12;cnt=np.add.reduceat(mask.astype(int),ss);z=w[:,:,None]*(sg*2*err[i]*mask/np.maximum(cnt[i],1))[:,None,None]*normal[i,None,:];G.append(np.stack([np.bincount(j.ravel(),weights=z[:,:,k].ravel(),minlength=len(y))for k in range(3)],1))
 return q,G
def met(Y,t):return dict(groups=[d['metrics'](y,t)for d,y in zip(ns,Y)],cross=cross(Y,t))
def good(q):return all(d['good'](x)for d,x in zip(ns,q['groups']))and not q['cross']['violations']
def key(q):return (sum(x['negativeDetTets']for x in q['groups']),sum(x['sumViolationSquared']+x['localMonotoneSeverity']+x['boneGuard']['severity']for x in q['groups'])+q['cross']['severity'])
sz=np.cumsum([0]+[d['N']*3 for d in ns])
def flatten(Y):return np.concatenate([y.ravel()for y in Y])
def stepper(prev,t):
 p=[d['prepare'](y,t)for d,y in zip(ns,prev)];seed=[x[0]for x in p];q=met(seed,t)
 if good(q):return seed,q,0
 def unpack(x):return [b[3](x[sz[i]:sz[i+1]])for i,b in enumerate(p)]
 def obj(x):
  Y=unpack(x);v=[];G=[]
  for i,b in enumerate(p):f,g=b[2](x[sz[i]:sz[i+1]]);v.append(f);G.append(g.reshape(ns[i]['N'],3))
  z,grad=cross(Y,t,True);cw=120.;return sum(v)+cw*z['severity']/9,flatten([a+cw*d['gradproject'](b)*d['scale'][:,None]/9 for a,b,d in zip(G,grad,ns)])
 best=seed;bestq=q;it=0
 class Stop(Exception):pass
 def cb(x):
  nonlocal best,bestq,it
  it+=1
  if it%5:return
  y=unpack(x);q=met(y,t)
  if key(q)<key(bestq):best,bestq=y,q
  if good(q):best,bestq=y,q;raise Stop
 try:
  op=minimize(obj,np.zeros(sz[-1]),jac=True,method='L-BFGS-B',callback=cb,options={'maxiter':int(os.getenv('QA_ITERS','900')),'ftol':1e-13,'gtol':1e-7,'maxcor':15,'maxls':25})
  y=unpack(op.x);q=met(y,t)
  if key(q)<key(bestq):best,bestq=y,q
 except Stop:pass
 return best,bestq,it
t=float(meta['fraction']);Y=[d['prev'] for d in ns];step=float(os.getenv('QA_COUPLED_STEP','.015'));hist=[];tag='lat135-h3-coupled-fixed-priority0830';f=G/(tag+'-scaffold.npz');mf=f.with_suffix('.json')
q=met(Y,t);print('H3 coupled initial',t,[(x['badTets'],x['localMonotoneBadTets'],x['boneGuard']['violations'])for x in q['groups']],q['cross'],flush=True);assert good(q)
def save():
 q=met(Y,t);assert good(q);D={}
 for c,d,y in zip([7,8],ns,Y):
  assert np.max(abs(d['V']@y[d['support']]-d['target'](t)[0]))<1e-8
  for k,v in [('lo',d['lo']),('n',d['n']),('activeNodes',d['I']),('sourceIndices',d['ix']),('activeField',y)]:D[k+str(c)]=v
 tmp=f.with_name(f.stem+'-tmp.npz');np.savez_compressed(tmp,**D);tmp.replace(f);tmp=mf.with_suffix('.tmp');tmp.write_text(json.dumps(dict(scope=__doc__,fraction=t,lastStep=step,seedFileSHA=meta['fileSHA'],fileSHA=H(f.read_bytes()),fieldSHAs=[H(y.tobytes())for y in Y],metrics=q,history=hist,cutProof=cutProof,ledgerSHA=H(Path('research/20270101-0730/lat135-cross-separator-ledger0730.json.gz').read_bytes()),releaseReady=False),indent=2));tmp.replace(mf)
if os.getenv('QA_H3_COUPLED_RESUME'):
 z=np.load(f);q=json.load(open(mf));assert H(f.read_bytes())==q['fileSHA'] and q['seedFileSHA']==meta['fileSHA'];t=float(q['fraction']);Y=[z['activeField7'],z['activeField8']];assert [H(y.tobytes())for y in Y]==q['fieldSHAs'] and good(met(Y,t));hist=q['history'];step=min(float(os.getenv('QA_COUPLED_STEP','.015')),q['lastStep']*1.5)
save()
while t<1-1e-12:
 nxt=min(t+step,1);y,q,it=stepper(Y,nxt);ok=good(q);hist.append(dict(t=nxt,step=step,accepted=ok,it=it,metrics=q));print('H3 COUPLED',nxt,ok,'mat',[x['badTets']for x in q['groups']],'bone',[x['boneGuard']['violations']for x in q['groups']],'cross',q['cross']['violations'],'it',it,'sec',round(time.time()-ts,1),flush=True)
 if ok:t=nxt;Y=y;save();step=min(float(os.getenv('QA_COUPLED_STEP','.015')),step*1.5)
 else:step=min(step,nxt-t)*.5
 if step<1/512 or time.time()-ts>float(os.getenv('QA_TIME_CAP','850')):break
(G/(tag+'.json')).write_text(json.dumps(dict(scope=__doc__,reached=t,history=hist,final=met(Y,t),cutProof=cutProof,releaseReady=False),indent=2))
if t==1:
 for c,d,y in zip([7,8],ns,Y):
  J,W=g.weights(d['node'],d['lo'],d['cn'],6.);full=np.einsum('ij,ijk->ik',W,d['c0']['field'][J]);full[d['I']]=y;j,w=g.weights(g.X[d['ix']],d['lo'],d['n'],3.);pos=(np.einsum('ij,ijk->ik',w,full[j])*g.S).astype('<f4');_,des=d['target'](1);assert np.array_equal(pos[np.searchsorted(d['ix'],d['pin'])],(des*g.S).astype('<f4'))
  p=G/(tag+'-g'+str(c)+'.npz');np.savez_compressed(p,lo=d['lo'],n=d['n'],step=3.,field=full,sourceIndices=d['ix'],position=pos,retained=d['occ'],boundary=d['bound'],referenceRotation=d['Rd'](1));p.with_suffix('.json').write_text(json.dumps(dict(scope=__doc__,group=c,sourceGroups=[c],mode='fixed',angle=135,reached=1,fileSHA=H(p.read_bytes()),fieldSHA=H(full.tobytes()),positionSHA=H(pos.tobytes()),ambientGlobalMonotoneCertified=False,releaseReady=False),indent=2))
