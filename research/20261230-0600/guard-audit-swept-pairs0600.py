"""All 97 native F32 knot nonadjacent self-contact, using one conservative
whole-track triangle AABB union broadphase. Independent exact rational
classifier on SAT potential pairs; sampled only, not continuous."""
import numpy as np,json,hashlib,sys,time
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);EPS=1e-7;S=.00555
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'))
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('cfg=json.loads')],'old SAT/broadphase helper','exec'))
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=Path('../../work0600/stage/research/20261230-0600/absolute-contact-guard0600.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='14f0d131f611759280957abbaaf75b3ea34d4ad412c75b99e873151d281a4be7';q=np.load(qpath);F=p['sourceFaces'];A=p['anglesDeg'];B=p['nodesWorldFloat32'];I=q['index'];Z=B.copy();Z[:,I]=q['position'];deltaProof=json.load(open('../../work0600/stage/research/20261230-0600/guard-delta0600.json'));assert deltaProof['candidateSHA']==hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest();I=np.asarray(deltaProof['index'],int);cf=np.asarray(deltaProof['faceIds'],int);assert np.array_equal(cf,np.flatnonzero(np.isin(F,I).any(1)))
# Whole-track union in physical mm, no interpolation assumed. Conservative
# union of both candidate and baseline source triangle AABBs.
lo=np.full((len(F),3),np.inf);hi=-lo.copy()
for i in range(len(A)):
 for v in (B[i],Z[i]):
  t=v[F].astype(float)/S;lo=np.minimum(lo,t.min(1));hi=np.maximum(hi,t.max(1))
# AABB bounding spheres for whole-track union. Conservative exact AABB
# intersection check follows the inflated sphere search.
cc=(lo+hi)/2;rr=N((hi-lo)/2);pairs=[];bins=np.frexp(rr)[1]
for b in np.unique(bins):
 ids=np.flatnonzero(bins==b);tree=cKDTree(cc[ids]);upper=rr[ids].max()
 for k in range(0,len(cf),400):
  ii0=cf[k:k+400];ls=tree.query_ball_point(cc[ii0],rr[ii0]+upper+EPS);ii=np.repeat(ii0,[len(x)for x in ls]);jj=ids[np.concatenate([np.asarray(v,int)for v in ls])]
  ok=(ii!=jj)&((lo[ii]<=hi[jj]+EPS)&(lo[jj]<=hi[ii]+EPS)).all(1);ii,jj=ii[ok],jj[ok];ok=~(F[ii,:,None]==F[jj,None,:]).any((1,2));p0=np.sort(np.c_[ii[ok],jj[ok]],axis=1);pairs.append(p0)
pairs=np.unique(np.concatenate(pairs),axis=0);print('whole union nonadjacent pairs',len(pairs),flush=True)
# Compare completeness of swept candidate set to old single-frame broad at
# 87, 88.5, 90 independently, for both source and corrected.
keys=set(map(tuple,pairs))
for i in [0,len(A)//2,len(A)-1]:
 for v in (B[i],Z[i]):
  t=v[F].astype(float)/S;checked=0
  for aa,bb in broad(t[cf],t):
   a=cf[aa];b=bb;ok=(a!=b)&~(F[a,:,None]==F[b,None,:]).any((1,2));p0=np.sort(np.c_[a[ok],b[ok]],axis=1);assert all(tuple(r)in keys for r in p0);checked+=len(p0)
  print('independent old broad matches',A[i],checked,flush=True)
def audit(v):
 t=v[F].astype(float)/S;a=t[pairs[:,0]];b=t[pairs[:,1]];ok=((a.min(1)<=b.max(1)+EPS)&(b.min(1)<=a.max(1)+EPS)).all(1);selected=np.flatnonzero(ok);h=set();u=set();exactTests=0
 for k in range(0,len(selected),4000):
  ii=selected[k:k+4000];sel=ii[sat(a[ii],b[ii])<=EPS]
  for i in sel:
   x,y=map(int,pairs[i]);kind,_=classify(v[F[x]],v[F[y]]);exactTests+=1
   if kind=='degenerate':u.add((x,y))
   elif kind!='separated':h.add((x,y))
 return h,u,len(selected),exactTests
out={'scope':__doc__,'sourceSHA':str(q['sourceSHA']),'candidateSHA':hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest(),'wholeUnionPairs':len(pairs),'changedFaces':len(cf),'rows':[],'releaseReady':False};o=Path('../../work0600/stage/research/20261230-0600/guard-nonadjacent-all0530.json')
np.savez_compressed('/tmp/guard-swept-union0600.npz',pairs=pairs.astype('<u4'),changedFaces=cf.astype('<u4'))
for i,e in enumerate(A):
 b,u,n,c=audit(B[i]);v,w,m,d=audit(Z[i]);row={'angle':float(e),'baseContacts':len(b),'candidateContacts':len(v),'new':len(v-b),'removed':len(b-v),'newUncertain':len(w-u),'newPairs':sorted(v-b),'uncertainPairs':sorted(w-u),'baseAABB':n,'candidateAABB':m,'exactTests':[c,d]};out['rows'].append(row)
 if i%8==0 or row['new']or row['newUncertain']:print(row,flush=True)
 o.write_text(json.dumps(out,indent=2,default=int))
out['complete']=True;o.write_text(json.dumps(out,indent=2,default=int));print('summary',sum(r['new']for r in out['rows']),sum(r['newUncertain']for r in out['rows']),flush=True)
