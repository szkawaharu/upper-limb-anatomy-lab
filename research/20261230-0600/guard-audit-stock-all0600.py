"""All 97 source native knots vs 15 original stock neighbor muscles.
Offline reconstruction verified against 7 actual CPU source exports, exact
source attributes and prior independent 90° export; intermediate poses
offline, not new browser renders. Conservative whole-track broadphase,
SAT and exact rational near-pair classification. Not continuous."""
import numpy as np,json,hashlib,time
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);EPS=1e-7;S=.00555
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'))
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('cfg=json.loads')],'old SAT/broadphase helper','exec'))
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=Path('../../work0600/stage/research/20261230-0600/absolute-contact-guard0600.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='14f0d131f611759280957abbaaf75b3ea34d4ad412c75b99e873151d281a4be7';q=np.load(qpath);F=p['sourceFaces'];A=p['anglesDeg'];B=p['nodesWorldFloat32'];I=q['index'];Z=B.copy();Z[:,I]=q['position'];deltaProof=json.load(open('../../work0600/stage/research/20261230-0600/guard-delta0600.json'));assert deltaProof['candidateSHA']==hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest();cf=np.asarray(deltaProof['faceIds'],int);assert np.array_equal(cf,np.flatnonzero(np.isin(F,deltaProof['index']).any(1)))
D=Path('/tmp/stock-native0530');r=json.load(open(D/'receipt.json'));assert r['allPassed']and not r['failures']and len(r['source'])==17 and len(r['poses'])==97
actual=json.load(open(Path('../stage/research/20261230-0530/stock-seven-source-manifest0530.json')));ref={p['fullPose']['elev']:{r['id']:r for r in p['rows']}for p in actual['poses']};assert len(ref)==7
assert np.array_equal(A,[p['angle']for p in r['poses']])
def union(v,faces):
 lo=np.full((len(faces),3),np.inf);hi=-lo.copy()
 for i in range(len(v)):
  t=v[i][faces].astype(float)/S;lo=np.minimum(lo,t.min(1));hi=np.maximum(hi,t.max(1))
 return lo,hi
lo,hi=union(B,F[cf]);l,h=union(Z,F[cf]);lo=np.minimum(lo,l);hi=np.maximum(hi,h);ac=(lo+hi)/2;ar=N((hi-lo)/2)
out={'scope':__doc__,'candidateSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'sourceReceiptSHA':H((D/'receipt.json').read_bytes()),'changedFaces':len(cf),'actualSourceAngleCount':len(ref),'muscles':[],'releaseReady':False};o=Path('../../work0600/stage/research/20261230-0600/guard-neighbor-all0530.json')
for src in r['source']:
 name=src['id']
 if name in ['v59TrapUpper','v59Lat']:continue
 f=src['files']['faces'];raw=(D/'reference'/f['name']).read_bytes();assert H(raw)==f['sha'];G=np.frombuffer(raw,'<u4').reshape(-1,3)
 V=[]
 for x in r['poses']:
  f0=x['files'][name];b=(D/f0['name']).read_bytes();assert H(b)==f0['sha'];V.append(np.frombuffer(b,'<f4').reshape(-1,3))
  if x['angle']in ref:assert f0['sha']==ref[x['angle']][name]['positions']['sha']and f['sha']==ref[x['angle']][name]['faces']['sha']
 V=np.stack(V);bl,bh=union(V,G);bc=(bl+bh)/2;br=N((bh-bl)/2);bins=np.frexp(br)[1];ps=[]
 for b in np.unique(bins):
  ids=np.flatnonzero(bins==b);good=((bl[ids]<=hi.max(0)+EPS)&(lo.min(0)<=bh[ids]+EPS)).all(1);ids=ids[good]
  if not len(ids):continue
  tree=cKDTree(bc[ids]);upper=br[ids].max()
  for k in range(0,len(cf),400):
   ii0=np.arange(k,min(k+400,len(cf)));ls=tree.query_ball_point(ac[ii0],ar[ii0]+upper+EPS);ii=np.repeat(ii0,[len(x)for x in ls]);jj=ids[np.concatenate([np.asarray(v,int)for v in ls])];ok=((lo[ii]<=bh[jj]+EPS)&(bl[jj]<=hi[ii]+EPS)).all(1);ps.append(np.c_[cf[ii[ok]],jj[ok]])
 pairs=np.unique(np.concatenate(ps),axis=0) if ps else np.empty((0,2),dtype=int);keys=set(map(tuple,pairs))
 # Reconfirm union completeness on three exact actual source poses.
 for i in [0,len(A)//2,len(A)-1]:
  for v in (B[i],Z[i]):
   a=v[F[cf]].astype(float)/S;b=V[i][G].astype(float)/S
   for j,k in broad(a,b):assert all((int(x),int(y))in keys for x,y in zip(cf[j],k))
 def audit(v,w):
  if not len(pairs):return set(),set(),0,0
  a=v[F[pairs[:,0]]].astype(float)/S;b=w[G[pairs[:,1]]].astype(float)/S;sel=np.flatnonzero(((a.min(1)<=b.max(1)+EPS)&(b.min(1)<=a.max(1)+EPS)).all(1));h=set();u=set();ex=0
  for st in range(0,len(sel),3000):
   j=sel[st:st+3000];j=j[sat(a[j],b[j])<=EPS]
   for k in j:
    x,y=map(int,pairs[k]);typ,_=classify(v[F[x]],w[G[y]]);ex+=1
    if typ=='degenerate':u.add((x,y))
    elif typ!='separated':h.add((x,y))
  return h,u,len(sel),ex
 rows=[]
 for i,a in enumerate(A):
  b,u,n,c=audit(B[i],V[i]);v,w,m,d=audit(Z[i],V[i]);rows.append({'angle':float(a),'baseline':len(b),'candidate':len(v),'new':len(v-b),'removed':len(b-v),'newUncertain':len(w-u),'newPairs':sorted(v-b),'uncertainPairs':sorted(w-u),'baseAABB':n,'afterAABB':m,'exactTests':[c,d]})
 rr={'muscle':name,'wholeUnionPairs':len(pairs),'rows':rows,'new':sum(x['new']for x in rows),'removed':sum(x['removed']for x in rows),'newUncertain':sum(x['newUncertain']for x in rows)};out['muscles'].append(rr);print({k:v for k,v in rr.items()if k!='rows'},flush=True);o.write_text(json.dumps(out,indent=2,default=int))
out['complete']=len(out['muscles'])==15;out['summary']={'poses':len(A),'muscles':15,'new':sum(r['new']for r in out['muscles']),'removed':sum(r['removed']for r in out['muscles']),'newUncertain':sum(r['newUncertain']for r in out['muscles'])};o.write_text(json.dumps(out,indent=2,default=int));print(out['summary'],flush=True)
