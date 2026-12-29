"""Independent decode of exact 85–87 source from existing original 87 F32
anchor and durable lower chart parts. Never infer missing source poses."""
import numpy as np,json,hashlib,zstandard as zstd,sys
from pathlib import Path as P
H=lambda b:hashlib.sha256(b).hexdigest()
D=P(sys.argv[1]if len(sys.argv)>1 else 'research/20261230-0630');O=P(sys.argv[2]if len(sys.argv)>2 else '/tmp/native85-87-0630.npz');p=np.load('/tmp/dual-trap0500/native-trap-p90-87-90-exact.npz');m=json.load(open(D/'p90-85-87-original0630.json'))
X=p['rest'];F=p['sourceFaces'];C=p['classes'];base=p['nodesWorldFloat32'][0];assert H(X.tobytes())==m['restSHA']and H(F.astype('<u4').tobytes())==m['faceSHA']and H(C.tobytes())==m['classesSHA']and H(base.tobytes())==m['baseSHA']
v=(np.clip(np.floor((X-X.min(0))/np.ptp(X,axis=0)*1023),0,1023)).astype('u4');code=np.zeros(len(X),'u4')
for k in range(10):
 for j in range(3):code|=((v[:,j]>>k)&1)<<(3*k+j)
order=np.argsort(code,kind='stable');rev=np.argsort(order);assert H(order.astype('<u4').tobytes())==m['orderSHA'];parts=[]
for f in m['parts']:
 b=(D/f['name']).read_bytes();assert len(b)==f['bytes']and H(b)==f['sha'];parts.append(b)
packed=b''.join(parts);assert len(packed)==m['packedBytes']and H(packed)==m['sha'];raw=zstd.ZstdDecompressor().decompress(packed,max_output_size=int(np.prod(m['shape'])*4));u=np.frombuffer(raw,'u1').reshape(4,-1).T.copy().view('<u4').reshape(m['shape']);u=(u>>np.uint32(1))^(-(u&np.uint32(1)).astype('<u4'));u=np.cumsum(u,axis=1,dtype='<u4')[:,rev];b=base.reshape(1,-1,3).view('<u4');Q=np.concatenate([b,b+np.cumsum(u,axis=0,dtype='<u4')]).view('<f4');assert [H(q.tobytes())for q in Q]==m['frameSHA'];np.savez_compressed(O,rest=X,sourceFaces=F,classes=C,anglesDeg=np.array(m['anglesReverse'][::-1]),nodesWorldFloat32=Q[::-1]);print('exact lower source',len(Q),H(O.read_bytes()))
