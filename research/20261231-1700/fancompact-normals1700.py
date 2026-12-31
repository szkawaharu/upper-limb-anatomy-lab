"""Compare identical retained vertex positions but area-weighted normal
change from exact fan re-triangulation. This is not actual rendered
acceptance. Original-source parent visibility shortlist from prior
same-body rear 105 frame; no clinical texture/shape claim."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid1700');H=lambda b:hashlib.sha256(b).hexdigest();A=D/'middle-last-local-h2-1600-combined-adaptive1630-part';B=D/'middle-adaptive-fancompact-1700-part'
r=json.load(open(A/'receipt.json'));q=json.load(open(B/'receipt.json'));z=np.load(G/'fan-remap1700.npz');keep=z['keptOriginalVertexIds']
def rd(P,file,typ,sha):
 b=(P/file).read_bytes();assert H(b)==sha;return np.frombuffer(b,typ).reshape(-1,3)
def norms(V,F):
 F=F.astype(int);a,b,c=V[F[:,0]],V[F[:,1]],V[F[:,2]];n=np.cross(b-a,c-a);x=np.zeros((len(V),3))
 # JS loop accumulates per triangle and vertex in face order.
 np.add.at(x,F.ravel(),np.repeat(n,3,axis=0));l=np.linalg.norm(x,axis=1);assert np.all(l>0);return (x/l[:,None]).astype('<f4')
X=rd(A,'middle-decoded.bin','<f8',r['decodedSHA']);F=rd(A,'middle-faces.bin','<u4',r['facesSHA']);Y=rd(B,'middle-decoded.bin','<f8',q['decodedSHA']);Gf=rd(B,'middle-faces.bin','<u4',q['facesSHA']);assert np.array_equal(X[keep],Y)
na=norms(X,F)[keep];nb=norms(Y,Gf);dp=np.einsum('ij,ij->i',na.astype(float),nb.astype(float));d=np.degrees(np.arccos(np.clip(dp,-1,1)));delta=np.linalg.norm(na-nb,axis=1)
p=np.fromfile(B/'middle-parents.bin','<u4');vp=np.fromfile('research/20261231-1630/visible-parent1630.u32','<u4');vis=np.unique(Gf[np.isin(p,vp)]);raw=np.arange(r['sourceVertices'])
def stat(i):
 a=d[i];b=delta[i];return dict(vertices=len(i),nonidenticalNormals=int(np.any(na[i]!=nb[i],axis=1).sum()),maxDeg=float(a.max(initial=0)),p50Deg=float(np.percentile(a,50)),p95Deg=float(np.percentile(a,95)),p99Deg=float(np.percentile(a,99)),over5=int((a>5).sum()),over15=int((a>15).sum()),maxDelta=float(b.max(initial=0)))
rec=dict(scope=__doc__,all=stat(np.arange(len(Y))),originalRaw=stat(raw),rearVisibleParentVertices=stat(vis),originalSubsetNormalSHA=H(na.tobytes()),newNormalSHA=H(nb.tobytes()),releaseReady=False);(G/'fancompact-normals1700.json').write_text(json.dumps(rec,indent=2));print(rec,flush=True)
