"""Compare all same-original-parent internal dihedral angles and previously
visible subset under identical source topology. No new visible attribution
for candidate before a native actual render."""
import numpy as np,json,hashlib,sys
from pathlib import Path
D=Path('../grid1400');G=Path('../grid0600');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
def read(tag):
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'))
 def rd(fn,t,h,d=3):
  b=(p/f'middle-{fn}.bin').read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,d)
 return rd('decoded','<f8','decodedSHA')/S,rd('faces','<u4','facesSHA'),rd('parents','<u4','parentSHA',1).ravel()
A,F,p=read('middle-shoulder-gap-b0130-hybrid')
edges=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);faces=np.repeat(np.arange(len(F)),3);order=np.lexsort((edges[:,1],edges[:,0]));e=edges[order];f=faces[order];assert np.array_equal(e[::2],e[1::2]);adj=f.reshape(-1,2);mask=p[adj[:,0]]==p[adj[:,1]];adj=adj[mask]
def ang(V,pairs):
 t=V[F];n=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);n/=np.linalg.norm(n,axis=1)[:,None];return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',n[pairs[:,0]],n[pairs[:,1]]),-1,1)))
vis=np.array([q['adjacentFaces']for q in json.load(open(G/'middle-visible-crease-witness0600.json'))],int)
def compare(x,y):
 d=y-x;return dict(points=len(x),improvedOver1=int((d< -1).sum()),worsenedOver1=int((d>1).sum()),maxWorse=float(d.max(initial=0)),maxImprove=float((-d).max(initial=0)),meanDelta=float(d.mean()),thresholds={str(t):dict(before=int((x>t).sum()),after=int((y>t).sum()),newly=int(((x<=t)&(y>t)).sum()))for t in [20,30,45,60]},maxBefore=float(x.max(initial=0)),maxAfter=float(y.max(initial=0)))
rows=[]
for tag in sys.argv[1:]:
 B,F1,p1=read(tag);assert np.array_equal(F,F1)and np.array_equal(p,p1);r=dict(tag=tag,allInternal=compare(ang(A,adj),ang(B,adj)),baselineVisible=compare(ang(A,vis),ang(B,vis)));rows.append(r);print(r,flush=True)
(G/'middle-crease-global-screen0600.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
