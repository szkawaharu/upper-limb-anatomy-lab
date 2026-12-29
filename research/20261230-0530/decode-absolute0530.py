"""Restore exact absolute-shape research track from original native 87–90
and corrected relative chart plus compact 202-node local XOR delta."""
import numpy as np,hashlib,sys
from pathlib import Path as P
H=lambda b:hashlib.sha256(b).hexdigest()
p=P(sys.argv[1] if len(sys.argv)>1 else '/tmp/native0530/native-trap-p90-87-90-exact.npz');qpath=P(sys.argv[2]if len(sys.argv)>2 else '/tmp/ramp0530.npz');assert hashlib.file_digest(open(qpath,'rb'),'sha256').hexdigest()=='422793bec4baebbbe17cafb48b20bdbb4d3e1e2ae2982c2a8db17148b4ec61ee'
a=np.load(p);q=np.load(qpath);B=a['nodesWorldFloat32'];assert np.array_equal(a['anglesDeg'],q['angles'])and not a['classes'][q['index']].any();B[:,q['index']]=q['position']
f=P('research/20261230-0530/ramp-absolute-lattice-localdelta0530.npz');assert H(f.read_bytes())=='93a8c33cc071d6b4e41f2f65c887be67b90c3563dfb7223a0d52cadefaf2f94d';z=np.load(f);I=z['baseIndices'];ids=z['index'];j=np.searchsorted(I,ids);assert np.array_equal(I[j],ids)and not a['classes'][ids].any()and np.array_equal(z['angles'],a['anglesDeg']);V=B[:,I].copy();V.view('u4')[:,j]^=np.ascontiguousarray(z['xor'].T).view('u4').reshape(len(V),len(ids),3);assert [H(v.tobytes())for v in V]==list(z['frameSHA'])
out=P(sys.argv[3]if len(sys.argv)>3 else '/tmp/absolute0530.npz');np.savez_compressed(out,index=I,angles=z['angles'],position=V,sourceSHA=q['sourceSHA']);assert H(out.read_bytes())==str(z['candidateSHA'])=='37cfee7946078c1f2db109f6a93c2baff9fd2276b654ef1774f2e93f90e575b6';print('exact absolute native knots reconstructed',len(V),H(out.read_bytes()))
