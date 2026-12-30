"""Evaluate exact localized source partition on two disjoint compact PL
blocks (main 0.25 field + trap support). All original owners unchanged.
Only local new source geometry is subdivided, not relocated."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from fractions import Fraction as Q
from functools import lru_cache
D=Path('../../work1300/results');B=Path('../../work1300/low025corrected');O=Path('../../work1300/local025');O.mkdir(exist_ok=True);S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
base=np.load(B/'compact-common-partition1200.npz');r0=json.load(open(B/'common-source-partition1200.json'));q=np.load(D/'local-trap-partition1300.npz');r=json.load(open(D/'local-trap-partition1300.json'));assert not r['parentEdgePartitionIssues'];child=q['parent'];F=q['faces'];parent=base['parent'][child];mainTet=base['tet'][child];localTet=q['tet'];oldN=len(base['source']);fullN=r0['sourceVertices']+r0['newVertices'];oldnew=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()));added=json.loads(gzip.decompress((D/'local-trap-partition1300-exact.json.gz').read_bytes()));coords=[tuple(Q(x)for x in p)for p in added];used=np.r_[base['used'],np.arange(fullN,fullN+len(coords))]
@lru_cache(None)
def src(i):
 j=int(base['used'][i]);return tuple(Q.from_float(float(x))/S for x in base['source'][j])if j<r0['sourceVertices']else tuple(Q(x)for x in oldnew[j-r0['sourceVertices']])
def mapq(x,g):
 W=g['mapped'];lo=tuple(Q.from_float(float(v))for v in g['origin']);h=Q.from_float(float(g['step']));n=tuple(map(int,g['sourceShape']));hi=tuple(lo[j]+h*(n[j]-1)for j in range(3))
 if any(x[j]<lo[j]or x[j]>hi[j]for j in range(3)):return x
 k=tuple(min(n[j]-2,int((x[j]-lo[j])//h))for j in range(3));u=[(x[j]-lo[j]-h*k[j])/h for j in range(3)];o=sorted(range(3),key=lambda j:-u[j]);v=[u[j]for j in o];w=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];assert all(z>=0 for z in w)and sum(w)==1
 a=list(k);b=a.copy();b[o[0]]+=1;c=b.copy();c[o[1]]+=1;d=[k[j]+1 for j in range(3)];N=[tuple(Q.from_float(float(x))for x in W[tuple(p)])for p in [a,b,c,d]]
 return tuple(sum(w[i]*N[i][j]for i in range(4))for j in range(3))
def f32(q):
 x=np.float32(float(q));a=Q.from_float(float(x))
 if a==q:return x
 y=np.nextafter(x,np.float32(np.inf if a<q else -np.inf),dtype=np.float32);b=Q.from_float(float(y));da,db=abs(q-a),abs(q-b)
 return y if db<da or(db==da and int(y.view(np.uint32))%2==0)else x
append=np.array([[f32(x*S)for x in p]for p in coords],dtype='<f4');X=np.r_[base['source'],append];assert np.unique(parent).size==r0['sourceFaces']
np.savez_compressed(O/'compact-common-partition1200.npz',source=X,faces=F,parent=parent,tet=mainTet,localTet=localTet,used=used,origin=base['origin'],step=base['step'],sourceShape=base['sourceShape'])
gz=gzip.compress(json.dumps(oldnew+added,separators=(',',':')).encode(),mtime=0);(O/'common-source-partition1200-exact.json.gz').write_bytes(gz);r1={**r0,'scope':'Main exact source partition plus point-contact and local disjoint block subdivision.','newVertices':len(oldnew)+len(added),'exactCoordinatesGzipSHA':H(gz),'exactCoordinatesDecodedSHA':H(gzip.decompress(gz))};(O/'common-source-partition1200.json').write_text(json.dumps(r1,indent=2));rc={'scope':__doc__,'originalVertices':r0['sourceVertices'],'inputVertices':oldN,'outputVertices':len(X),'inputFaces':len(base['faces']),'outputFaces':len(F),'localPartitionReceipt':r,'parentsCoverage':int(np.unique(parent).size),'facesSHA':H(F.tobytes()),'parentSHA':H(parent.tobytes()),'usedSHA':H(used.tobytes()),'releaseReady':False};(O/'compact-common-partition1200.json').write_text(json.dumps(rc,indent=2))
for mode in ['fixed','slide']:
 m0=np.load(D/f'low025-corrected-{mode}1300.npz');m1=np.load(D/f'low-local-trap-{mode}1300.npz');a=np.fromfile(B/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3);diag=np.load(B/f'conforming-common-{mode}1200-diagnostic.npz');source64=diag['source64'][base['used']];mapped=diag['mapped64'].copy()
 lo=m1['origin'];hi=lo+float(m1['step'])*(m1['sourceShape']-1);inside=np.flatnonzero(((source64>=lo)&(source64<=hi)).all(1));srcAppend=np.array([[float(x)for x in p]for p in coords]);newmap=[]
 for i in inside:
  p=src(int(i));z=mapq(p,m1);a[i]=[f32(x*S)for x in z];mapped[base['used'][i]]=[float(x)for x in z]
 for p in coords:newmap.append(mapq(mapq(p,m0),m1))
 v=np.r_[a,np.asarray([[f32(x*S)for x in z]for z in newmap],dtype='<f4')];v.tofile(O/f'compact-common-{mode}1200.f32');np.savez_compressed(O/f'conforming-common-{mode}1200-diagnostic.npz',source64=np.r_[diag['source64'],srcAppend],mapped64=np.r_[mapped,np.array([[float(x)for x in z]for z in newmap])],sourceRound=np.r_[diag['sourceRound'],append]);print(mode,'updated original compact vertices',len(inside),'new',len(coords), 'posSHA',H(v.tobytes()),flush=True)
print(rc['outputVertices'],rc['outputFaces'],flush=True)
