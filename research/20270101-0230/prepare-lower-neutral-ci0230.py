"""Rebuild neutral WebKit payload from immutable raw material source and
committed display LOD source IDs; confirm same hashes as numerical audit."""
from pathlib import Path
import numpy as np,json,hashlib
from fractions import Fraction as Q
R=Path('research/20270101-0230');O=Path('../grid0230/lower-neutral-visual-payload');O.mkdir(exist_ok=True,parents=True);P=Path('../grid0230/lower-neutral-ci-source');m=json.load(open(R/'lower-neutral-payload-manifest0230.json'));H=lambda b:hashlib.sha256(b).hexdigest()
raw=np.fromfile(P/'raw.f64','<f8').reshape(-1,3);F0=np.fromfile(P/'faces.u32','<u4').reshape(-1,3);assert H(raw.tobytes())==m['sourceAtlasSHA']and H(F0.tobytes())==m['sourceFaceSHA'];Z=R/'lower-lod-contact-a0230.npz';z=np.load(Z);proof=json.load(open(R/'lower-lod-contact-a0230-contact-proof0230.json'));assert H(Z.read_bytes())==m['candidateSHA']==proof['sha']and proof['rawExternalPairs']==proof['retainedSameExternalPairs']==12054
S=Q(111,20000)
def ww(v):
 a,b,c=[Q(float(x))for x in v];return [float(-(a+14)*S),float(Q(17,10)+(c-1341)*S),float((b+72)*S+Q(2,25))]
X=np.array([ww(v)for v in raw],'<f8');assert H(X.tobytes())==m['sourceWorldSHA']
for r in m['rows']:
 V,F=(X,F0)if r['mode']=='raw0'else(X[z['sourceVertexIds']],z['faces']);hi=V.astype('<f4');lo=(V-hi.astype(float)).astype('<f4');dec=hi.astype(float)+lo.astype(float);assert H(dec.tobytes())==r['decodedSHA']
 for key,hs,a in [('hi','highSHA',hi),('lo','lowSHA',lo),('f','facesSHA',F.astype('<u4'))]:
  b=a.tobytes();assert H(b)==r[hs];(O/r[key]).write_bytes(b)
(O/'manifest.json').write_text(json.dumps(m,indent=2));print('Raw and LOD payload identities exact')
