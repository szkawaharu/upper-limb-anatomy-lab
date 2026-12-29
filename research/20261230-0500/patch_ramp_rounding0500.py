"""Address the single midpoint relative worsening by adding explicit tiny
edge length reserve to the adjacent native knots. Both endpoints source free.
Final source baseline and strict absolute gate remain unchanged."""
import numpy as np,hashlib
from pathlib import Path as P
H=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
p=P('checkpoint0500/ramp87-90-reserve2-shape-only0500.npz');assert H(p)=='d8d5c1b651ec1891bf940e2a3438b18e9354fa0e7384df4418f56557c35c31a5';z=np.load(p);idx=z['index'];A=z['angles'];V=z['position'].copy();i=np.searchsorted(idx,[61096,61600]);assert np.array_equal(idx[i],[61096,61600]);X=V.copy()
# Endpoint-pair adjustment within 87.03125–87.125°, exact original endpoints.
for k,e in enumerate(A):
 w={87.03125:.5,87.0625:1.,87.09375:1.,87.125:.5}.get(e,0)
 if not w:continue
 a,b=V[k,i].astype(float);v=b-a;v=v/np.linalg.norm(v);shift=v*(.0001*.00555*w)
 V[k,i[0]]=(a-shift).astype('<f4');V[k,i[1]]=(b+shift).astype('<f4')
o=P('checkpoint0500/ramp87-90-reserve2-rounding0500.npz');np.savez_compressed(o,index=idx,angles=A,position=V,sourceSHA=z['sourceSHA']);assert np.array_equal(V[0],X[0])and np.array_equal(V[-1],X[-1]);print(H(o),flush=True)
