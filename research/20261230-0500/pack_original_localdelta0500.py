from pathlib import Path as P
import numpy as np,hashlib,json
H=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
P0=P('replay/recovery1226-1830/work/next90');a=P0/'1830-p90-trap-80-90-initial.npz';b=P0/'1830-p90-trap-80-90-smallface.npz';assert H(a)=='0485af6b8932f32a293d39180a4b0b28313b8ad297a0ed87b6063692e7471ef7';assert H(b)=='5b598ebba68affab46d97c9d1a20c18c8700a26d4179715024155a1d22cee8d0'
a0=np.load(a);b0=np.load(b);Q=a0['nodesWorldFloat32'];U=b0['nodesWorldFloat32'];assert all(np.array_equal(a0[k],b0[k])for k in ['rest','sourceFaces','classes','anglesDeg'])
ids=np.flatnonzero((Q.view('u4')!=U.view('u4')).any((0,2)));assert not a0['classes'][ids].any();d=np.ascontiguousarray(Q[:,ids].view('u4')^U[:,ids].view('u4')).view('u1').reshape(-1,4).T.copy()
o=P('checkpoint0500/p90-80-90-original-localdelta0500.npz');np.savez_compressed(o,ids=ids,xor=d,sourceSHA=H(a),candidateSHA=H(b));v=np.load(o);R=Q.copy();R.view('u4')[:,ids]^=np.ascontiguousarray(v['xor'].T).view('u4').reshape(len(Q),len(ids),3);assert np.array_equal(R,U)
print('exact',len(ids),o.stat().st_size,H(o),flush=True)
