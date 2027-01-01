"""Same ideal source map compact mesh vs full candidate, numerical bidirectional
surface sampling at every vertex, edge midpoint, triangle centroid. Together
with exact source partition and parent-pair audit, still not native normal/
contour performance or real-device acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,gzip
G=Path('../grid0930');D=Path('../grid1400');Q=Path('research/20270101-0930');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
def load(p):
 r=json.load(open(p/'receipt.json'))
 def rd(n,h,t):
  b=(p/('trap-'+n+'.bin')).read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,3)
 return rd('decoded','decodedSHA','<f8')/S,rd('faces','facesSHA','<u4'),r
A,FA,r0=load(D/'upper-lip-h6-100-0930-part');B,FB,r1=load(D/'upper-lip-sparse100-0930-part')
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def points(V,F):
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.vstack([V[I],V[E].mean(1),V[F].mean(1)])
rows=[]
for a,b,V,F,W,J in [('full','sparse',A,FA,B,FB),('sparse','full',B,FB,A,FA)]:
 P=points(V,F);maxd=0.;over=0;unc=0
 with nd.Mesh(W,J)as M:
  for i in range(0,len(P),100000):
   d,_,_,flag,_=M.query(P[i:i+100000],threads=4);maxd=max(maxd,float(abs(d).max(initial=0)));over+=int((abs(d)>1e-8).sum());unc+=int(((flag!=0)&(abs(d)>1e-6)).sum())
 r=dict(fromMesh=a,toMesh=b,points=len(P),maxUnsignedMm=maxd,above1e8Mm=over,uncertainNonzero=unc);rows.append(r);print(r,flush=True)
p=G/'upper-lip-h6-100-0930-stock-audit';q=G/'upper-lip-sparse100-0930-stock-audit';a=json.load(open(p/'summary.json'));b=json.load(open(q/'summary.json'));add=lost=0
for r in a['rows']:
 k=r['key'];x=set(map(tuple,json.load(gzip.open(p/(k+'-ledger.json.gz')))['pairs']));y=set(map(tuple,json.load(gzip.open(q/(k+'-ledger.json.gz')))['pairs']));add+=len(y-x);lost+=len(x-y)
r={'scope':__doc__,'fullDecodedSHA':r0['decodedSHA'],'sparseDecodedSHA':r1['decodedSHA'],'rows':rows,'exactStockParentPairs':{'full':a['external'],'sparse':b['external'],'new':add,'lost':lost,'sparseSelf':b['internal'],'uncertain':b['unresolved']},'releaseReady':False};(Q/'upper-lip-sparse-distance0930.json').write_text(json.dumps(r,indent=2))
