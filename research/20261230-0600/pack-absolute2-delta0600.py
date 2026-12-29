"""Exact transfer/recovery certificate: absolute time2 candidate from prior
relative-corrected 97-pose chart using actual 210 free-node XOR delta.
All other native coordinates and continuous free chords/analytic pins identical."""
import numpy as np,hashlib,json
from pathlib import Path as P
H=lambda b:hashlib.sha256(b).hexdigest()
D=P('../../work0600/stage/research/20261230-0600')
p=np.load('/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=P('/tmp/ramp0530.npz');q=np.load(qpath);zpath=D/'ramp87-90-absolute-time2-0600.npz';z=np.load(zpath)
assert H(qpath.read_bytes())=='422793bec4baebbbe17cafb48b20bdbb4d3e1e2ae2982c2a8db17148b4ec61ee';assert H(zpath.read_bytes())=='05e7f7d30e8187a421a293015f9c4af61557bfff7cf6b93d8691e4fcd5b7a8b7'
B=p['nodesWorldFloat32'];R=B.copy();R[:,q['index']]=q['position'];Z=B.copy();Z[:,z['index']]=z['position'];I=np.flatnonzero((R!=Z).any((0,2)));F=p['sourceFaces'];C=p['classes'];assert len(I)==210 and not C[I].any()and np.isin(I,z['index']).all()and np.array_equal(R[-1],Z[-1]);faces=np.flatnonzero(np.isin(F,I).any(1));assert len(faces)==893
xi=np.bitwise_xor(R[:,I].view('<u4'),Z[:,I].view('<u4'));V=R[:,z['index']].copy();j=np.searchsorted(z['index'],I);V.view('<u4')[:,j]^=xi;assert np.array_equal(V,z['position'])
packed=D/'absolute2-delta0600.npz';np.savez_compressed(packed,index=I,baseIndices=z['index'],angles=z['angles'],xor=xi,frameSHA=np.asarray([H(v.tobytes())for v in V]),candidateSHA=H(zpath.read_bytes()),sourceSHA=str(z['sourceSHA']))
restored=D/'absolute2-restored0600.npz';np.savez_compressed(restored,index=z['index'],angles=z['angles'],position=V,sourceSHA=z['sourceSHA']);assert H(restored.read_bytes())==H(zpath.read_bytes())
r={'scope':__doc__,'baseSHA':H(qpath.read_bytes()),'candidateSHA':H(zpath.read_bytes()),'packedSHA':H(packed.read_bytes()),'bytes':packed.stat().st_size,'nodes':len(I),'index':I.tolist(),'faces':len(faces),'faceIds':faces.tolist(),'restoredExact':True,'fixedPinsExact':True,'endpoint90Exact':True,'maxDeltaMm':float(np.linalg.norm((R[:,I].astype(float)-Z[:,I].astype(float))/.00555,axis=2).max()),'releaseReady':False};(D/'absolute2-delta0600.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k not in ['index','faceIds']})
