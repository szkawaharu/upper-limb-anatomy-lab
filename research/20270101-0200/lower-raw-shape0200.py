"""Exact source topology retained in raw fan prolongation diagnostics.
Quantify all source triangle edge/area ratios, owner and neutral return
at measured poses. No candidate accepted based on topology alone."""
from pathlib import Path
import json,numpy as np,hashlib
G=Path('../grid0200');P=G/'lower-raw';R=G/'lower-raw-rig';k='v59TrapLower';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
rec=json.load(open(R/'receipt.json'));attr=json.load(open(G/'lower-raw-attributes0200.json'));assert rec['allPassed'] and len(rec['rawReplay']['rows'])==14
raw=np.fromfile(P/(k+'-rest64.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);assert H(raw.tobytes())==attr['rawSourceWorldSHA']and H(F.tobytes())==attr['rawFacesSHA']
X=raw/S;Tri=X[F];norm=lambda v:np.linalg.norm(v,axis=-1);E0=norm(Tri-Tri[:,[1,2,0]]);A0=norm(np.cross(Tri[:,1]-Tri[:,0],Tri[:,2]-Tri[:,0]));assert E0.min()>0 and A0.min()>0
def vol(T):
 T=T-T.mean((0,1));return np.einsum('ij,ij->i',T[:,0],np.cross(T[:,1],T[:,2])).sum()/6
V0=vol(Tri);out=[]
for p in rec['rawReplay']['rows']:
 ang=p['angle']
 for m in p['modes']:
  t=m['mode'];b=(R/m['positions']['name']).read_bytes();assert H(b)==m['positions']['sha'];Y=np.frombuffer(b,'<f8').reshape(-1,3)/S;tri=Y[F];er=norm(tri-tri[:,[1,2,0]])/E0;ar=norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]))/A0;bad=((er<.5)|(er>2)).any(1);ba=(ar<.5)|(ar>2);nr=norm(Y-X)
  q=dict(angle=ang,mode=t,edgeFaceViolations=int(bad.sum()),areaViolations=int(ba.sum()),unionBad=int((bad|ba).sum()),edgeRange=[float(er.min()),float(er.max())],areaRange=[float(ar.min()),float(ar.max())],volumeRatio=float(vol(tri)/V0),maxDisplacementMm=float(nr.max()),invalidFrames=m['invalidFrames'],ownerMaxErrorMm=m['ownerMaxWorldError']/S)
  out.append(q);print(q,flush=True)
(G/'lower-raw-shape0200.json').write_text(json.dumps(dict(scope=__doc__,sourceVolumeMm3=float(V0),rows=out,releaseReady=False),indent=2))
