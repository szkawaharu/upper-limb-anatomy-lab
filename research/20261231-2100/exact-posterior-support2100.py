"""Check exact rational nonzero barycentric source support of every
posterior raw and split canonical vertex on H6 shared lattice. Compare
locked coordinates against independently checked nested H6 field.
No numerical threshold may omit a necessary source support."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,gzip,sys,time,math
D=Path('../grid1400');G=Path('../grid2100');P=D/'shared-midpost-canonical2100';H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000)
tag=sys.argv[1];z=np.load(D/(tag+'.npz'));lo=tuple(Q(float(x))for x in z['lo']);n=tuple(map(int,z['n']));h=Q(float(z['step']));frozen=set(map(int,z['posteriorFrozenNodes']));part=D/'shared-midpost-canonical-partition-h6-p000';stem='shared-midpost-canonical-partition2100'
m=json.load(open(P/'manifest.json'));rg=next(x for x in m['ranges']if x['id']=='v60DeltPost');r=json.load(open(part/(stem+'.json')));a=np.load(part/(stem+'.npz'));X=np.fromfile(P/'rawAtlas.f64','<f8').reshape(-1,3);F=a['faces'];pa=a['parent'];sel=(pa>=rg['faceStart'])&(pa<rg['faceEnd']);ids=np.union1d(np.arange(rg['vertexStart'],rg['vertexEnd']),np.unique(F[sel]));assert H(X.tobytes())==r['sourceSHA']and H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentsSHA']
b=(part/(stem+'-exact.json.gz')).read_bytes();assert H(b)==r['exactCoordinatesGzipSHA'];raw=gzip.decompress(b);assert H(raw)==r['exactCoordinatesDecodedSHA'];new=json.loads(raw)
def mm(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
used=set();missing=[];ts=time.time()
for i in ids:
 p=mm(X[i]) if i<len(X) else [Q(x)for x in new[i-len(X)]];u=[(p[k]-lo[k])/h for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q)
 order=sorted(range(3),key=lambda k:-q[k]);a0,b0,d0=[q[k]for k in order];w=[1-a0,a0-b0,b0-d0,d0];assert sum(w)==1
 nodes=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]];stride=[n[1]*n[2],n[2],1]
 for k in order:nodes.append(nodes[-1]+stride[k])
 for j,wt in zip(nodes,w):
  if wt>0:
   used.add(j)
   if j not in frozen:missing.append((int(i),j,str(wt)))
seed='deltpost-a135-h6-mix0.25-1900-stockguard1900-screen1930-backtrack90-adaptive1930-quad2000-none-latest-t1-w0.05-m0.003-snapshot1000-atten3-2000-contact-priority2000-nested1930';p=np.load(D/(seed+'.npz'));ix=np.array(sorted(used));coords=np.indices(n).reshape(3,-1).T*float(h)+np.asarray(lo,float);vi=np.rint((coords[ix]-p['lo'])/p['step']).astype(int);assert ((vi>=0)&(vi<p['n'])).all();ip=np.ravel_multi_index(vi.T,tuple(p['n']));exact=np.array_equal(z['field'][ix],p['field'][ip]);out=dict(scope=__doc__,tag=tag,posteriorExactSourceVertices=len(ids),nonzeroRationalSupport=len(used),frozenNodes=len(frozen),missingCount=len(missing),missingExamples=missing[:20],sourceNodeCoordinatesByteIdentical=bool(exact),sourceAtlasSHA=r['sourceSHA'],partitionSHA=r['arraySHA'],fieldSHA=H(z['field'].tobytes()),seconds=time.time()-ts,releaseReady=False);(G/(tag+'-exact-support2100.json')).write_text(json.dumps(out,indent=2));print(out,flush=True)
