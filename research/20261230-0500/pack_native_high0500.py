"""Compact exact original p90 high trajectory transport anchored to previously
stored original 90° F32 GPU payload. No new geometry; verify all frame hashes."""
from pathlib import Path as P
import numpy as np,hashlib,json,zlib,base64,zstandard as zstd
H=lambda b:hashlib.sha256(b).hexdigest()
src=P('replay/recovery1226-1830/work/next90/1830-p90-trap-80-90-smallface.npz');assert hashlib.file_digest(open(src,'rb'),'sha256').hexdigest()=='5b598ebba68affab46d97c9d1a20c18c8700a26d4179715024155a1d22cee8d0'
q=np.load(src);angles=q['anglesDeg'];X=q['rest'];Q=q['nodesWorldFloat32'];F=q['sourceFaces'];C=q['classes'];assert H(Q[-1].tobytes())=='5ec0c89977e7cf03b9dfa73fcd560cfecd188e23bdc8114d6212540a0a5211ba'
# Reverse exact temporal differences from original 90 anchor. Morton reorder
# whole vertices to improve coherence; order stored as explicit deterministic formula.
v=(np.clip(np.floor((X-X.min(0))/np.ptp(X,axis=0)*1023),0,1023)).astype('u4')
code=np.zeros(len(X),'u4')
for k in range(10):
 for j in range(3):code|=((v[:,j]>>k)&1)<<(3*k+j)
order=np.argsort(code,kind='stable');rev=np.argsort(order)
O=P('checkpoint0500');out={'scope':__doc__,'sourceSHA':hashlib.file_digest(open(src,'rb'),'sha256').hexdigest(),'restSHA':H(X.tobytes()),'faceSHA':H(F.astype('<u4').tobytes()),'classesSHA':H(C.tobytes()),'orderSHA':H(order.astype('<u4').tobytes()),'baseSHA':H(Q[-1].tobytes()),'ranges':[],'releaseReady':False}
for lo in [89.,87.]:
 A=angles[angles>=lo];V=Q[angles>=lo][::-1].copy();U=V.view('<u4');diff=U[1:]-U[:-1];modes={}
 for label,v0 in [('raw',diff),('morton',diff[:,order])]:
  for mode in ['temporal','spatial']:
   x=v0.copy()
   if mode=='spatial':x[:,1:]=v0[:,1:]-v0[:,:-1]
   za=(x<<np.uint32(1))^(-(x>>np.uint32(31)).astype('<u4'))
   b=np.ascontiguousarray(za).view('u1').reshape(-1,4).T.copy().tobytes();p=zstd.ZstdCompressor(level=10,threads=2).compress(b);modes[label+'-'+mode]=len(p)
   if len(p)==min(modes.values()):best=(label,mode,p)
 label,mode,p=best
 # independently reconstruct all bytes from endpoint seed, not by reading source rows.
 raw=zstd.ZstdDecompressor().decompress(p,max_output_size=diff.nbytes);v0=np.frombuffer(raw,'u1').reshape(4,-1).T.copy().view('<u4').reshape(diff.shape);v0=(v0>>np.uint32(1))^(-(v0&1).astype('<u4'))
 if mode=='spatial':v0=np.cumsum(v0,axis=1,dtype='<u4')
 if label=='morton':v0=v0[:,rev]
 restored=np.concatenate([U[:1],U[:1]+np.cumsum(v0,axis=0,dtype='<u4')]);assert np.array_equal(restored,U)
 path=O/f'p90-{lo:g}-90-original0500.zst';path.write_bytes(p);r={'range':[lo,90],'frames':len(V),'shape':list(diff.shape),'codec':label+'-'+mode,'sizes':modes,'packedBytes':len(p),'sha':H(p),'frameSHA':[H(x.tobytes())for x in V],'anglesReverse':A[::-1].tolist(),'exact':True}
 out['ranges'].append(r);print(lo,r['frames'],r['codec'],len(p),modes,flush=True)
(O/'p90-native-high-pack0500.json').write_text(json.dumps(out,indent=2))
