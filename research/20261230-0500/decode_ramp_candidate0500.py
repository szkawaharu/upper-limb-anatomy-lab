"""Reconstruct screened research candidate from exact original high chart and
compact local delta. Exact 87, 90 endpoints; absolute/continuous contact not approved."""
from pathlib import Path as P
import numpy as np,hashlib,json,sys
H=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
D=P('research/20261230-0500');base=P(sys.argv[1]if len(sys.argv)>1 else '/tmp/dual-trap0500/native-trap-p90-87-90-exact.npz');q=np.load(base);A=q['anglesDeg'];B=q['nodesWorldFloat32'];C=q['classes'];m=json.load(open(D/'p90-native-high-pack0500.json'));r=m['ranges'][0];assert [hashlib.sha256(x.tobytes()).hexdigest()for x in B[::-1]]==r['frameSHA'];assert np.array_equal(A,r['anglesReverse'][::-1])
p=D/'ramp-reserve2-exact-localdelta0500.npz';assert H(p)=='a900b9fdfb26845204561285f1988126845ce089cddacc58e66fc88ffbeae0fd';z=np.load(p);idx=z['baseIndices'];ids=z['indices'];assert not C[idx].any() and np.array_equal(A,z['angles']);P0=P('research/20261230-0400/divfree100-cumulative-0.35-0400.npz');assert H(P0)==str(z['targetSHA']);t=np.load(P0);I=t['index'];dif=t['position'].astype(float)-B[-1,I].astype(float);pos=np.searchsorted(idx,I);assert np.array_equal(idx[pos],I);R=B[:,idx].copy()
for k,e in enumerate(A):
 w=(e-87)/3;w=w*w*(3-2*w);R[k,pos]=(R[k,pos].astype(float)+w*dif).astype('<f4')
j=np.searchsorted(idx,ids);assert np.array_equal(idx[j],ids);R.view('u4')[:,j]^=np.ascontiguousarray(z['xor'].T).view('u4').reshape(len(A),len(ids),3)
assert [hashlib.sha256(v.tobytes()).hexdigest()for v in R]==list(z['frameSHA'])
patch=json.load(open(D/'ramp-lattice-patch0500.json'))
for e,v,d,s in patch['changes']:
 k=np.searchsorted(A,e);j=np.searchsorted(idx,v);assert A[k]==e and idx[j]==v;R[k,j,d]=np.nextafter(R[k,j,d],np.float32(np.inf if s>0 else -np.inf),dtype=np.float32)
m=json.load(open(D/'ramp-final-framehash0500.json'));assert [hashlib.sha256(v.tobytes()).hexdigest()for v in R]==m['frames'];out=P(sys.argv[2]if len(sys.argv)>2 else '/tmp/ramp-lattice0500.npz');np.savez_compressed(out,index=idx,angles=A,position=R,sourceSHA=z['sourceSHA']);print('exact restored candidate frames',len(A),'file sha',H(out))
