"""Compact exact archived lower 85–87 p90 source, anchored at known
87° F32 coordinates. Every frame round-trips to original source.
No synthetic extrapolation, no new Library file."""
import numpy as np,json,hashlib,zstandard as zstd
from pathlib import Path as P
H=lambda b:hashlib.sha256(b).hexdigest()
p=P('replay/recovery1226-1830/work/next90/1830-p90-trap-80-90-smallface.npz');sha=hashlib.file_digest(open(p,'rb'),'sha256').hexdigest();assert sha=='5b598ebba68affab46d97c9d1a20c18c8700a26d4179715024155a1d22cee8d0'
z=np.load(p);A=z['anglesDeg'];X=z['rest'];Q=z['nodesWorldFloat32'];F=z['sourceFaces'];C=z['classes'];lo=85.;hi=87.;sel=(A>=lo)&(A<=hi);a=A[sel];v=Q[sel][::-1].copy();assert a[0]==85 and a[-1]==87 and len(a)==65;orig=np.load('/tmp/dual-trap0500/native-trap-p90-87-90-exact.npz');assert np.array_equal(v[0],orig['nodesWorldFloat32'][0])and np.array_equal(X,orig['rest'])and np.array_equal(F,orig['sourceFaces'])and np.array_equal(C,orig['classes'])
xyz=(np.clip(np.floor((X-X.min(0))/np.ptp(X,axis=0)*1023),0,1023)).astype('u4');code=np.zeros(len(X),'u4')
for k in range(10):
 for j in range(3):code|=((xyz[:,j]>>k)&1)<<(3*k+j)
order=np.argsort(code,kind='stable');rev=np.argsort(order);U=v.view('<u4');diff=U[1:]-U[:-1];d=diff[:,order].copy();d[:,1:]=diff[:,order][:,1:]-diff[:,order][:,:-1];zz=(d<<np.uint32(1))^(-(d>>np.uint32(31)).astype('<u4'));raw=np.ascontiguousarray(zz).view('u1').reshape(-1,4).T.copy().tobytes();packed=zstd.ZstdCompressor(level=10,threads=2).compress(raw);print('bytes',len(packed),flush=True)
raw=zstd.ZstdDecompressor().decompress(packed,max_output_size=diff.nbytes);v0=np.frombuffer(raw,'u1').reshape(4,-1).T.copy().view('<u4').reshape(diff.shape);v0=(v0>>np.uint32(1))^(-(v0&1).astype('<u4'));v0=np.cumsum(v0,axis=1,dtype='<u4')[:,rev];restored=np.concatenate([U[:1],U[:1]+np.cumsum(v0,axis=0,dtype='<u4')]);assert np.array_equal(restored,U)
D=P('results');out=D/'p90-85-87-original0630.zst';out.write_bytes(packed);m={'scope':__doc__,'sourceSHA':sha,'restSHA':H(X.tobytes()),'faceSHA':H(F.astype('<u4').tobytes()),'classesSHA':H(C.tobytes()),'orderSHA':H(order.astype('<u4').tobytes()),'baseSHA':H(v[0].tobytes()),'range':[85,87],'frames':len(v),'shape':list(diff.shape),'codec':'morton-spatial','packedBytes':len(packed),'sha':H(packed),'frameSHA':[H(q.tobytes())for q in v],'anglesReverse':a[::-1].tolist(),'exact':True,'releaseReady':False}
# Fixed 180000 byte chunks (divisible by 3) for manageable source blobs.
chunks=[]
for i in range(0,len(packed),180000):
 data=packed[i:i+180000];name=f'p90-85-87-original0630.zst.part{i//180000:02d}';(D/name).write_bytes(data);chunks.append({'name':name,'bytes':len(data),'sha':H(data)})
m['parts']=chunks;(D/'p90-85-87-original0630.json').write_text(json.dumps(m,indent=2));print('roundtrip',m['sha'],'parts',len(chunks))
