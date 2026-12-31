"""Independent native check against exact decoded H3 candidate, both
the exact 169251 prior sample set and expanded 218567 sample set.
Fixed middle source reserve remains immutable."""
from pathlib import Path
import json,sys,numpy as np,hashlib,importlib.util
D=Path('../grid1400');G=Path('../grid0130');S=.00555;tag=sys.argv[1];P=D/(tag+'-part');q=json.load(open(P/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
def rd(fn,t,h):b=(P/fn).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
V=rd('trap-decoded.bin','<f8',q['decodedSHA'])/S;F=rd('trap-faces.bin','<u4',q['facesSHA']);spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
out=[]
with nd.Mesh(V,F)as M:
 for pad in [3,5]:
  z=np.load(G/f'reciprocal-middle-samples-pad{pad}.npz');meta=json.load(open(G/f'reciprocal-middle-samples-pad{pad}.json'));assert q['facesSHA']==meta['upperFaceSHA'] and H(z['Q'].tobytes())==meta['posedSampleSHA']
  d,f,b,fl,_=M.query(z['Q'],threads=4);a=np.maximum(-z['d0'],0)-z['reserve'];c=np.maximum(-d,0)-z['reserve'];bad=np.flatnonzero((c>np.maximum(a,.005)+1e-6)|((fl!=0)&(abs(d)>1e-6)))
  rr=dict(pad=pad,points=len(a),worsened=len(bad),uncertain=int(((fl!=0)&(abs(d)>1e-6)).sum()),beforeAbove0p01=int((a>.01).sum()),afterAbove0p01=int((c>.01).sum()),beforeAbove0p05=int((a>.05).sum()),afterAbove0p05=int((c>.05).sum()),positiveSum=[float(np.maximum(x,0).sum())for x in (a,c)],maxExtra=[float(x.max())for x in (a,c)],improved=int((c<a-1e-6).sum()),witnesses=[dict(sourceMm=z['X'][i].tolist(),poseMm=z['Q'][i].tolist(),face=int(f[i]),bary=b[i].tolist(),before=float(a[i]),after=float(c[i]))for i in bad[:50]]);out.append(rr);print({k:v for k,v in rr.items()if k!='witnesses'},flush=True)
(G/(tag+'-reciprocal-pads0130.json')).write_text(json.dumps(dict(scope=__doc__,tag=tag,candidateSHA=q['decodedSHA'],rows=out,releaseReady=False),indent=2))
