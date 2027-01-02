"""Independent rational coarse/fine evaluation of the local H3 serratus
hybrid source mesh. Every exact boundary coordinate agrees with the
original fixed coarse piecewise map; all 56,829 inherited static raw
proxy points remain mathematically identical. Split encoded child shape
and source identity are checked independently. No actual device or release."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,hashlib,sys,math,time
G=Path('../grid1900');P=Path('../grid1830/serratus');O=Path('../grid1830/serratus-localh3-source1830');tag=sys.argv[1];fine=G/(tag+'-fine-meta.npz') if tag!='base1900' else G/'serratus-localh3-fresh1900-meta.npz';integer=G/(tag+'-fine-integers.json') if tag!='base1900' else G/'serratus-localh3-fresh1900-integers.json';out=G/(tag+'-serratus-part');out.mkdir(exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest();S=Q(111,20000);ts=time.time();coarse=np.load(G/'serratus-fresh1351900-h12.npz');z=np.load(fine);q=json.load(open(integer));a=np.load(O/'source.npz');r=json.load(open(O/'receipt.json'));assert r['allEdgeIncidence2']and r['allAreaConservedExact']and r['allFineChildrenNestedExact'];assert H(a['faces'].tobytes())==r['facesSHA']and H(a['parents'].tobytes())==r['parentsSHA']and H(a['sourceMm'].tobytes())==r['sourceMmSHA']
orig=np.fromfile(P/'rawAtlas.bin','<f8').reshape(-1,3);F0=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);proxy=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);assert H(orig.tobytes())==r['rawSHA']and H(F0.tobytes())==r['originalFacesSHA']and proxy.sum()==56829
def canon(v):
 x,y,z=[Q(float(x))for x in v];return (-(x+14),Q(17,10)/S+z-1341,y+72+Q(2,25)/S)
b=(O/'new-exact.json.gz').read_bytes();assert H(b)==r['coordsGzipSHA'];coords=[canon(v)for v in orig]+[tuple(Q(v)for v in row)for row in json.loads(gzip.decompress(b))];assert len(coords)==len(a['sourceMm'])
class Eval:
 def __init__(self,z,integer=None):
  self.lo=tuple(Q(float(v))for v in z['lo']);self.n=tuple(map(int,z['n']));self.h=Q(float(z['step']));self.hi=tuple(self.lo[k]+self.h*(self.n[k]-1)for k in range(3));self.stride=[self.n[1]*self.n[2],self.n[2],1]
  if integer is None:
   f=[float(v).as_integer_ratio()for v in z['field'].ravel()];self.den=max(d for _,d in f);assert all(self.den%d==0 for _,d in f);self.I=[[f[3*i+k][0]*(self.den//f[3*i+k][1])for k in range(3)]for i in range(len(z['field']))]
  else:self.den=integer['den'];self.I=integer['I'];assert len(self.I)==len(z['field'])
 def contains(self,p):return all(self.lo[k]<=p[k]<=self.hi[k]for k in range(3))
 def eval(self,p):
  u=[(p[k]-self.lo[k])/self.h for k in range(3)];cell=[min(self.n[k]-2,u[k]//1)for k in range(3)];v=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in v)
  o=sorted(range(3),key=lambda k:-v[k]);w=[1-v[o[0]],v[o[0]]-v[o[1]],v[o[1]]-v[o[2]],v[o[2]]];dd=math.lcm(*(x.denominator for x in w));num=[x.numerator*(dd//x.denominator)for x in w];assert sum(num)==dd and min(num)>=0
  nodes=[(cell[0]*self.n[1]+cell[1])*self.n[2]+cell[2]]
  for k in o:nodes.append(nodes[-1]+self.stride[k])
  return tuple(Q(sum(num[j]*self.I[nodes[j]][k]for j in range(4)),dd*self.den)for k in range(3))
C=Eval(coarse);L=Eval(z,q);# exact fixed node identity against coarse interpolation
fix=z['fixed'];node=np.indices(tuple(z['n'])).reshape(3,-1).T*float(z['step'])+z['lo']
for i in fix:
 p=tuple(Q(float(v))for v in node[i]);assert tuple(Q(v,L.den)for v in L.I[i])==C.eval(p)
Y=np.empty((len(coords),3),'<f8');count=bd=static=outside=0;sourceWorld=np.empty((len(orig),3),'<f8')
for i,p in enumerate(coords):
 c=C.eval(p)if (tag=='base1900' or not L.contains(p)or any(p[k] in (L.lo[k],L.hi[k])for k in range(3)))else None
 if L.contains(p):
  y=L.eval(p);count+=1
  if any(p[k] in (L.lo[k],L.hi[k])for k in range(3)):
   bd+=1;assert y==c,(i,p,y,c)
  if tag=='base1900':assert y==c,(i,p)
 else:y=c;outside+=1
 if i<len(orig):
  sourceWorld[i]=[float(v*S)for v in p]
  if proxy[i]:assert y==p,(i,p,y);static+=1
 Y[i]=[float(v*S)for v in y]
 if i%100000==0:print('map',tag,i,flush=True)
assert static==56829
hi=Y.astype('<f4');low=(Y-hi.astype(float)).astype('<f4');dec=hi.astype(float)+low.astype(float);assert np.array_equal(low.astype(float),dec-hi.astype(float))
assert np.array_equal(hi[:len(orig)][proxy],sourceWorld[proxy].astype('<f4'))
F=a['faces'];pa=a['parents'];X=a['sourceMm'];ed=ar=deg=0;mn=[float('inf')]*2;mx=[0.,0.]
for i in range(0,len(F),30000):
 f=F[i:i+30000];p=X[f];y=dec[f]/float(S);e0=np.linalg.norm(p-p[:,[1,2,0]],axis=-1);e1=np.linalg.norm(y-y[:,[1,2,0]],axis=-1);n0=np.cross(p[:,1]-p[:,0],p[:,2]-p[:,0]);n1=np.cross(y[:,1]-y[:,0],y[:,2]-y[:,0]);r0=np.linalg.norm(n0,axis=1);r1=np.linalg.norm(n1,axis=1);deg+=int(((r0==0)|(r1==0)).sum());er=e1/e0;ra=r1/r0;ed+=int(((er<.5)|(er>2)).sum());ar+=int(((ra<.5)|(ra>2)).sum());mn=[min(mn[0],float(er.min())),min(mn[1],float(ra.min()))];mx=[max(mx[0],float(er.max())),max(mx[1],float(ra.max()))]
for k,v in [('hi',hi),('lo',low),('decoded',dec),('source-mm',X),('source-original',orig),('source-faces',F0),('faces',F),('parents',pa)]:v.tofile(out/f'{k}.bin')
rec=dict(scope=__doc__,tag=tag,coarseFieldSHA=H(coarse['field'].tobytes()),fineIntegerSHA=H(integer.read_bytes()),sourceOriginalSHA=H(orig.tobytes()),sourceFacesSHA=H(F0.tobytes()),sourceMmSHA=H(X.tobytes()),facesSHA=H(F.tobytes()),parentsSHA=H(pa.tobytes()),decodedSHA=H(dec.tobytes()),hiSHA=H(hi.tobytes()),lowSHA=H(low.tobytes()),childFaces=len(F),childVertices=len(dec),insideFine=count,outsideFine=outside,exactBoundaryVertices=bd,exactStaticProxyPoints=static,baseExactCoarseEquivalence=(tag=='base1900'),edgeViolations=ed,areaViolations=ar,degenerate=deg,minEdgeArea=mn,maxEdgeArea=mx,seconds=time.time()-ts,releaseReady=False);(out/'receipt.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec,flush=True)
