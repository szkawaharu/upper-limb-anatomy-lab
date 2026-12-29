"""All 97 original native poses: corrected upper trapezius vs exact existing
native latissimus full mesh. Conservative whole-track AABB union, SAT then
original rational classifier for near/possible triangles. Sampled only."""
import numpy as np,json,hashlib,time
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);EPS=1e-7;S=.00555
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'))
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('cfg=json.loads')],'old SAT/broadphase helper','exec'))
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=Path('../../work0600/stage/research/20261230-0600/absolute-contact-guard0600.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='14f0d131f611759280957abbaaf75b3ea34d4ad412c75b99e873151d281a4be7';q=np.load(qpath);F=p['sourceFaces'];A=p['anglesDeg'];B=p['nodesWorldFloat32'];I=q['index'];Z=B.copy();Z[:,I]=q['position'];deltaProof=json.load(open('../../work0600/stage/research/20261230-0600/guard-delta0600.json'));assert deltaProof['candidateSHA']==hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest();cf=np.asarray(deltaProof['faceIds'],int);assert np.array_equal(cf,np.flatnonzero(np.isin(F,deltaProof['index']).any(1)));G=np.fromfile('/tmp/latposes0530/faces.u32','<u4').reshape(-1,3);assert H(G.tobytes())=='2418f315928ce002cf3e18abb768ffe835a3d6b8c57db4f1915da4716bc6faff'
refs={r['angle']:r['sha']for r in json.load(open(R/'20261230-0230/field-reference-hashes0200.json'))};V=[]
for a in A:
 b=Path('/tmp/latposes0530/'+str(float(a)).removesuffix('.0')+'.f32').read_bytes();assert H(b)==refs[a];V.append(np.frombuffer(b,'<f4').reshape(-1,3))
V=np.stack(V)
def union(v,faces):
 lo=np.full((len(faces),3),np.inf);hi=-lo.copy()
 for i in range(len(v)):
  t=v[i][faces].astype(float)/S;lo=np.minimum(lo,t.min(1));hi=np.maximum(hi,t.max(1))
 return lo,hi
lo,hi=union(B,F[cf]);l,h=union(Z,F[cf]);lo=np.minimum(lo,l);hi=np.maximum(hi,h);bl,bh=union(V,G);ac=(lo+hi)/2;ar=N((hi-lo)/2);bc=(bl+bh)/2;br=N((bh-bl)/2);bins=np.frexp(br)[1];ps=[]
for b in np.unique(bins):
 ids=np.flatnonzero(bins==b);tree=cKDTree(bc[ids]);upper=br[ids].max()
 for k in range(0,len(cf),400):
  ii0=np.arange(k,min(k+400,len(cf)));ls=tree.query_ball_point(ac[ii0],ar[ii0]+upper+EPS);ii=np.repeat(ii0,[len(x)for x in ls]);jj=ids[np.concatenate([np.asarray(v,int)for v in ls])]
  ok=((lo[ii]<=bh[jj]+EPS)&(bl[jj]<=hi[ii]+EPS)).all(1);ps.append(np.c_[cf[ii[ok]],jj[ok]])
pairs=np.unique(np.concatenate(ps),axis=0);keys=set(map(tuple,pairs));print('whole union pairs',len(pairs),flush=True)
for i in [0,len(A)//2,len(A)-1]:
 for v in (B[i],Z[i]):
  a=v[F[cf]].astype(float)/S;b=V[i][G].astype(float)/S;nn=0
  for j,k in broad(a,b):assert all((int(x),int(y))in keys for x,y in zip(cf[j],k));nn+=len(j)
  print('old broad matches',A[i],nn,flush=True)
def audit(v,w):
 a=v[F[pairs[:,0]]].astype(float)/S;b=w[G[pairs[:,1]]].astype(float)/S;sel=np.flatnonzero(((a.min(1)<=b.max(1)+EPS)&(b.min(1)<=a.max(1)+EPS)).all(1));h=set();u=set();ex=0
 for st in range(0,len(sel),4000):
  j=sel[st:st+4000];j=j[sat(a[j],b[j])<=EPS]
  for k in j:
   x,y=map(int,pairs[k]);typ,_=classify(v[F[x]],w[G[y]]);ex+=1
   if typ=='degenerate':u.add((x,y))
   elif typ!='separated':h.add((x,y))
 return h,u,len(sel),ex
out={'scope':__doc__,'candidateSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'wholeUnionPairs':len(pairs),'changedFaces':len(cf),'rows':[],'releaseReady':False};o=Path('../../work0600/stage/research/20261230-0600/guard-lat-all0530.json')
for i,a in enumerate(A):
 b,u,n,c=audit(B[i],V[i]);v,w,m,d=audit(Z[i],V[i]);row={'angle':float(a),'baseline':len(b),'candidate':len(v),'new':len(v-b),'removed':len(b-v),'newUncertain':len(w-u),'newPairs':sorted(v-b),'uncertainPairs':sorted(w-u),'baseAABB':n,'afterAABB':m,'exactTests':[c,d]};out['rows'].append(row)
 if i%8==0 or row['new']or row['newUncertain']:print(row,flush=True)
 o.write_text(json.dumps(out,indent=2,default=int))
out['complete']=True;o.write_text(json.dumps(out,indent=2,default=int));print('summary',sum(r['new']for r in out['rows']),sum(r['newUncertain']for r in out['rows']),flush=True)
