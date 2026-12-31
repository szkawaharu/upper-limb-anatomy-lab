"""Original-source mixed-muscle separation guide from rejected actual
full LAT diagnostic. Select worst numerical SAT push per source
1mm centroid bin, then independently certify exact source separator
for each selected original parent/stock source face. Transport source
axis by stock neighbor triangle rest-to-posed frame rotation.
The guide is only an optimization proposal, not new attachments,
not actual signed muscle clearance and never a failed pose seed."""
from pathlib import Path
import numpy as np,json,hashlib,gzip
from fractions import Fraction as Q
H=lambda b:hashlib.sha256(b).hexdigest();G=Path('../grid0700/full-lat135-mixed0830');S=.00555;R=Path('/tmp/stock-broad0300')
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'))
def rd(k):
 a=M['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32');F0=rd('faces');r=json.load(open(G/'receipt.json'));V=np.fromfile(G/'decoded.bin','<f8').reshape(-1,3);F=np.fromfile(G/'faces.bin','<u4').reshape(-1,3);pa=np.fromfile(G/'parents.bin','<u4');assert H(V.tobytes())==r['decodedSHA']and H(F.tobytes())==r['facesSHA']and H(pa.tobytes())==r['parentSHA']
summary=json.load(open(G/'neighbor-summary-full-lat135-wdiagnostic-1230.json'));stock=json.load(open(R/'receipt.json'));assert stock['allPassed'];pose=next(x for x in stock['poses']if x['angle']==135)
from scipy.spatial.transform import Rotation
def e(x):return tuple(Q(float(a))for a in x)
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def sourceAxis(A,B):
 A=list(map(e,A));B=list(map(e,B));ea=[sub(A[(i+1)%3],A[i])for i in range(3)];eb=[sub(B[(i+1)%3],B[i])for i in range(3)];na=cross(ea[0],ea[1]);nb=cross(eb[0],eb[1]);axes=[na,nb]+[cross(a,b)for a in ea for b in eb]+[cross(a,na)for a in ea]+[cross(b,nb)for b in eb];best=None
 for n in axes:
  if not any(n):continue
  p=[dot(n,x)for x in A];q=[dot(n,x)for x in B];gap=min(q)-max(p)
  if gap<=0:n=tuple(-x for x in n);gap=min(p)-max(q)
  if gap>0:
   norm=float(dot(n,n))**.5;g=float(gap)/norm/S
   if best is None or g>best[0]:best=(g,n,gap,np.array([float(x)/norm for x in n]))
 assert best is not None
 return best
def push(A,B):
 a=A[[1,2,0]]-A;b=B[[1,2,0]]-B;na=np.cross(a[0],a[1]);nb=np.cross(b[0],b[1]);ax=np.array([na,nb]+[np.cross(x,y)for x in a for y in b]+[np.cross(na,x)for x in a]+[np.cross(nb,x)for x in b]);l=np.linalg.norm(ax,axis=1);ax=ax[l>1e-14]/l[l>1e-14,None];p=A@ax.T;q=B@ax.T;return float(np.min(np.r_[p.max(0)-q.min(0),q.max(0)-p.min(0)])/S)
def frame(B):
 u=B[1]-B[0];v=B[2]-B[0];n=np.cross(u,v);u=u/np.linalg.norm(u);n=n/np.linalg.norm(n);return np.c_[u,np.cross(n,u),n]
out=[]
for rr in summary['rows']:
 k=rr['muscle']
 if not rr['newSourceSeparatedParentPairs']:continue
 rec=next(x for x in stock['source']if x['id']==k)
 def read(p,r,d):
  b=(p/r['name']).read_bytes();assert H(b)==r['sha'];return np.frombuffer(b,d).reshape(-1,3)
 rest=read(R/'reference',rec['files']['rest'],'<f4');faces=read(R/'reference',rec['files']['faces'],'<u4');poseV=read(R,pose['files'][k],'<f4')
 a=json.load(gzip.open(G/f'full-lat135-{k}-ledger.json.gz'));assert a['newSourceSeparatedParentPairs']==len(a['witnesses'])==rr['newSourceSeparatedParentPairs'];bins={}
 for w in a['witnesses']:
  i,j,p=w['child'],w['stockFace'],w['parent'];assert pa[i]==p;cen=X[F0[p]].astype(float).mean(0)/S;key=tuple(np.floor(cen).astype(int));v=push(V[F[i]],poseV[faces[j]].astype(float))
  if key not in bins or v>bins[key][0]:bins[key]=(v,i,j,p)
 rows=[]
 for v,i,j,p in bins.values():
  A=X[F0[p]].astype(float);B0=rest[faces[j]].astype(float);B1=poseV[faces[j]].astype(float);gap,axis,gq,n0=sourceAxis(A,B0);rot=Rotation.from_matrix(frame(B1)@frame(B0).T).as_rotvec()
  rows.append(dict(parent=int(p),stockFace=int(j),axisQ=[str(x)for x in axis],sourceGapQ=str(gq),sourceGapMm=gap,unitSourceAxis=n0.tolist(),transportRotvec=rot.tolist(),stockSourceMm=(B0/S).tolist(),stockPoseMm=(B1/S).tolist(),priorNumericalPushMm=v))
 out.append(dict(muscle=k,newSourceSeparatedParents=rr['newSourceSeparatedParentPairs'],selectedSourceBins=len(rows),stockPoseSHA=pose['files'][k]['sha'],stockRestSHA=rec['files']['rest']['sha'],stockFacesSHA=rec['files']['faces']['sha'],rows=rows))
 print(k,len(a['witnesses']),len(rows),flush=True)
q=dict(scope=__doc__,angle=135,fullLATFieldSHAs=r['fieldSHAs'],sourceSHA=H(X.tobytes()),sourceFaceSHA=H(F0.tobytes()),rows=out,releaseReady=False)
p=Path('research/20270101-0830/full-lat-mixed-guide0830.json.gz');p.write_bytes(gzip.compress(json.dumps(q,separators=(',',':')).encode(),mtime=0));print('saved',sum(x['selectedSourceBins']for x in out),p.stat().st_size,H(p.read_bytes()),flush=True)
