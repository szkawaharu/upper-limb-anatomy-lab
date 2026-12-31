"""Source-only separating-axis ledger for every new separate-chart
LAT group7↔8 contact at actual135°, fixed and sliding (both rejected
fields used only to select witnesses, never as solver initial pose).
Recheck stored broad candidates and exact original/posed triangle
classification. For each disjoint original parent pair, store a
verified exact rational source separating axis, not a medical
attachment or actual posed clearance proof. Future coupled optimizer
may constrain all conforming child vertices on each side of a
transported axis; full cross/other-muscle/bone tests still required."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,subprocess,time
from fractions import Fraction as Q
from functools import lru_cache
H=lambda b:hashlib.sha256(b).hexdigest()
# Reuse exact original classifier and Part reader, not previous pair labels.
src=Path('research/20270101-0700/lat135-cross-component-audit0700.py').read_text()
src=src[src.index("P=Path('/tmp/native-lat-field0200')"):src.index('p,q=Part(A),Part(B);')]
S=Q(111,20000);exec(compile(src,'exact-original-pair-reader','exec'))
def qdot(a,b):return sum(x*y for x,y in zip(a,b))
def qsub(a,b):return tuple(x-y for x,y in zip(a,b))
def qcross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def qneg(a):return tuple(-x for x in a)
@lru_cache(None)
def sourceParent(k):return [tuple(Q.from_float(float(x))/S for x in X[i])for i in F0[k]]
@lru_cache(None)
def orient(k,l):
 A=sourceParent(k);B=sourceParent(l);ea=[qsub(A[(i+1)%3],A[i])for i in range(3)];eb=[qsub(B[(i+1)%3],B[i])for i in range(3)];na=qcross(ea[0],ea[1]);nb=qcross(eb[0],eb[1]);axes=[na,nb]+[qcross(a,b)for a in ea for b in eb]+[qcross(a,na)for a in ea]+[qcross(b,nb)for b in eb]
 wins=[]
 for axis in axes:
  if not any(axis):continue
  aa=[qdot(axis,x)for x in A];bb=[qdot(axis,x)for x in B];gap=min(bb)-max(aa)
  if gap<=0:axis=qneg(axis);gap=min(aa)-max(bb)
  if gap>0:
   norm=float(qdot(axis,axis))**.5;wins.append((float(gap)/norm,axis,gap))
 if not wins:return None
 g,a,gq=max(wins,key=lambda x:x[0]);n=float(qdot(a,a))**.5
 assert min(qdot(a,x)for x in B)>max(qdot(a,x)for x in A)
 return dict(parents=[k,l],axisQ=[str(x)for x in a],gapQ=str(gq),unitAxis=[float(x)/n for x in a],sourceGapMm=g)
G=Path('../grid0700');pairsByMode={}
for mode,ta,tb,crossname in [
 ('fixed','component135-checkpoint-g7-fixed-h6-p110-r0.5-m0.01','component135-checkpoint-g8-fixed-h6-p110-r0.6-m0.01','g7-g8-fixed-cross0700'),
 ('slide','guarded135-checkpoint-g7-slide-h6-p110-r0.5-m0.01','guarded135-checkpoint-g8-slide-h6-p110-r0.7-m0.01','g7-g8-slide-cross0700')]:
 p,q=Part(G/(ta+'-part')),Part(G/(tb+'-part'));D=G/crossname;previous=json.load(open(D/'exact-cross0700.json'));b=np.fromfile(D/'broad.u32','<u4').reshape(-1,2);assert len(b)==previous['broad']['exactCandidates']
 parents=set();actual=0;unresolved=0
 for i,j in b:
  a,_=classifyQ([p.y(int(k))for k in p.F[i]],[q.y(int(k))for k in q.F[j]])
  if a=='separated':continue
  if a=='degenerate':unresolved+=1;continue
  actual+=1;k=(int(p.pa[i]),int(q.pa[j]));s,_=classifyQ(sourceParent(k[0]),sourceParent(k[1]))
  if s=='separated':parents.add(k)
  if s=='degenerate':unresolved+=1
 assert actual==previous['actualContactChildren'] and len(parents)==previous['newSourceSeparatedParents'] and unresolved==previous['unresolved']
 rr=[];missing=[]
 for k in sorted(parents):
  row=orient(*k)
  if row is None:missing.append(k)
  else:rr.append(row)
 pairsByMode[mode]=dict(mode=mode,fieldSHA=[p.r['fieldSHA'],q.r['fieldSHA']],broadSHA=H((D/'broad.u32').read_bytes()),actualContactChildren=actual,newSeparatedParents=len(parents),separatorRows=rr,missing=missing,minSourceGapMm=min(x['sourceGapMm']for x in rr),maxSourceGapMm=max(x['sourceGapMm']for x in rr))
 print(mode,len(rr),'missing',len(missing),'gap',pairsByMode[mode]['minSourceGapMm'],pairsByMode[mode]['maxSourceGapMm'],flush=True)
out=dict(scope=__doc__,angle=135,sourceSHA=H(X.tobytes()),sourceFaceSHA=H(F0.tobytes()),rows=pairsByMode,releaseReady=False)
p=Path('research/20270101-0730/lat135-cross-separator-ledger0730.json.gz');p.write_bytes(gzip.compress(json.dumps(out,separators=(',',':')).encode(),mtime=0));print('saved',p,p.stat().st_size,H(p.read_bytes()),flush=True)
