"""Repair last interval edge176852's tiny interior shrink by exact native
F32 endpoint perturbation. Ninety-degree endpoint and all pins fixed.
Local F32 envelope tests on affected edge/face set in both adjoining
intervals. Independent whole-shape/self/bone recheck still required."""
import numpy as np,hashlib,json,itertools
from pathlib import Path
S=.00555;N=lambda v:np.linalg.norm(v,axis=-1)
D=Path('../../work0600/stage/research/20261230-0600');qpath=D/'absolute-contact-guard0600.npz';sha=hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest();assert sha==json.load(open(D/'absolute-contact-guard0600.json'))['candidateSHA']
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');q=np.load(qpath);B=p['nodesWorldFloat32'];B[:,q['index']]=q['position'];C=p['classes'];X=p['rest'];F=p['sourceFaces'];A=p['anglesDeg'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
edge=E[176852];assert np.array_equal(edge,[52333,53191])and not C[edge].any();ei=np.flatnonzero(np.isin(E,edge).any(1));fi=np.flatnonzero(np.isin(F,edge).any(1));assert not C[F[fi]].any()and not C[E[ei]].any()
s=(D/'guard-interval0600.py').read_text();exec(compile(s[s.index('def edge_bound('):s.index('rows=[];out=')],'local shape interval helper','exec'))
base=B[-2].copy();vec=(base[edge[1]].astype(float)-base[edge[0]].astype(float))/S;unit=vec/N(vec)
def test(v):
 rows=[]
 for a,b in [(B[-3],v),(v,B[-1])]:
  x=a.astype(float)/S;y=b.astype(float)/S;eps=N(np.spacing(np.maximum(np.abs(a),np.abs(b))).astype(float)/S*.5)+1e-9
  e=check(x,y,eps,ei,E[ei],L[ei]);f=check(x,y,eps,fi,F[fi],AA[fi]);rows.append({'edge':e,'face':f})
 return rows
best=None;trials=[]
for amp in [.0001,.0002,.0004,.0008,.0015,.003]:
 for a,b in [(0,1),(-1,0),(-.5,.5)]:
  v=base.copy();delta=np.stack([a*unit,b*unit])*amp;v[edge]=((v[edge].astype(float)/S+delta)*S).astype('<f4');r=test(v);n=sum(len(x[y]['unresolvedIds'])for x in r for y in ['edge','face']);target=0
  for x in r:
   target+=int(176852 in x['edge']['unresolvedIds'])
  row={'moveMm':amp,'weights':[a,b],'unresolved':n,'targetUnresolved':target,'rows':r};trials.append(row);print({k:v for k,v in row.items()if k!='rows'},flush=True)
  score=(target,n,amp)
  if best is None or score<best[0]:best=score,v,row
  if n==0:break
 if best[0][:2]==(0,0):break
score,v,row=best;assert score[0]==0;B[-2]=v;I=np.unique(np.r_[q['index'],edge]);out=D/'absolute-contact-guard-final0600.npz';np.savez_compressed(out,index=I,angles=A,position=B[:,I],sourceSHA=q['sourceSHA'])
rec={'scope':__doc__,'baseSHA':sha,'candidateSHA':hashlib.file_digest(open(out,'rb'),'sha256').hexdigest(),'best':row,'allTrials':trials,'maxDeltaMm':float(N((v[edge].astype(float)-base[edge].astype(float))/S).max()),'edge':edge.tolist(),'releaseReady':False};(D/'guard-final-edge0600.json').write_text(json.dumps(rec,indent=2));print('best',score,rec['candidateSHA'],rec['maxDeltaMm'])
