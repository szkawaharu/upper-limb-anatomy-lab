"""Independent exact-decoded signed depth audit against same immutable
fixed source/posed points. No release or clinical inference."""
from pathlib import Path
import json,sys,numpy as np,hashlib,importlib.util
D=Path('../grid1400');G=Path('../grid0200');S=.00555;tag=sys.argv[1];pad=sys.argv[2] if len(sys.argv)>2 else 'global';P=D/(tag+'-part');q=json.load(open(P/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
def rd(fn,t,h):b=(P/fn).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
V=rd('lower-decoded.bin','<f8',q['decodedSHA'])/S;F=rd('lower-faces.bin','<u4',q['facesSHA'])
f='lower-reciprocal-samples0200' if pad=='global' else 'lower-localh8-reciprocal0200'
meta=json.load(open(G/(f+'.json')));z=np.load(G/(f+'.npz'));assert H(z['Q'].tobytes())==meta['posedSampleSHA'] and H(z['X'].tobytes())==meta['sourceSampleSHA'];assert q['facesSHA']==meta['moverFaceSHA']
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(V,F)as M:d0,fi,bc,flags,_=M.query(z['Q'],threads=4)
a=np.maximum(-z['d0'],0)-z['reserve'];c=np.maximum(-d0,0)-z['reserve'];thr=z['threshold'];bad=np.flatnonzero((c>np.maximum(a,thr)+1e-6)|((flags!=0)&(abs(d0)>1e-6)))
row=dict(scope=__doc__,tag=tag,candidateSHA=q['decodedSHA'],points=len(a),worsened=len(bad),uncertain=int(((flags!=0)&(abs(d0)>1e-6)).sum()),beforeAboveThreshold=int((a>thr).sum()),afterAboveThreshold=int((c>thr).sum()),positiveSum=[float(np.maximum(x,0).sum())for x in (a,c)],maxExtra=[float(x.max())for x in (a,c)],improved=int((c<a-1e-6).sum()),witnesses=[dict(sourceMm=z['X'][i].tolist(),poseMm=z['Q'][i].tolist(),face=int(fi[i]),bary=bc[i].tolist(),before=float(a[i]),after=float(c[i]))for i in bad[:50]],releaseReady=False)
(G/(tag+'-reciprocal-independent0200.json')).write_text(json.dumps(row,indent=2));print({k:v for k,v in row.items()if k!='witnesses'},flush=True)
