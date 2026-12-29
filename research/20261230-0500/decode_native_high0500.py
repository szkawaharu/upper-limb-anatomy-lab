"""Decode exact original p90 native coordinate knots from checked-in compact
transport; validate original 90 anchor/rest/indices and every decoded frame."""
from pathlib import Path as P
import numpy as np,hashlib,json,base64,zlib,zstandard as zstd,sys
H=lambda b:hashlib.sha256(b).hexdigest()
R=P('research');D=R/'20261230-0500';m=json.loads((D/'p90-native-high-pack0500.json').read_text());r=next(x for x in m['ranges']if x['range']==[87.,90.])
def unpack(name):
 d=json.loads((R/name).read_text());raw=zlib.decompress(base64.b64decode(''.join((R/x).read_text()for x in d['parts'])));assert H(raw)==d['payloadSha256'];out={}
 for f in json.loads(raw)['files']:
  b=zlib.decompress(base64.b64decode(f['data']));assert len(b)==f['bytes'] and H(b)==f['sha256'];out[f['name']]=b
 return out
src=unpack('v077-20261229-0100-source-rest-manifest.json');X=np.frombuffer(src['trap-rest.f64'],'<f8').reshape(-1,3);C=np.frombuffer(src['trap-classes.u8'],'u1');assert H(X.tobytes())==m['restSHA'] and H(C.tobytes())==m['classesSHA'];base=unpack('v077-20261229-0100-trap90-absolute-manifest.json')['trap90-exact.f32'];assert H(base)==m['baseSHA']
s=sorted(D.glob('p90-87-90-original0500.zst.part*'));assert len(s)==r['parts']==28
packed=b''.join(x.read_bytes()for x in s);assert H(packed)==r['sha'] and len(packed)==r['packedBytes']
v=(np.clip(np.floor((X-X.min(0))/np.ptp(X,axis=0)*1023),0,1023)).astype('u4');code=np.zeros(len(X),'u4')
for k in range(10):
 for j in range(3):code|=((v[:,j]>>k)&1)<<(3*k+j)
order=np.argsort(code,kind='stable');rev=np.argsort(order);assert H(order.astype('<u4').tobytes())==m['orderSHA']
raw=zstd.ZstdDecompressor().decompress(packed,max_output_size=int(np.prod(r['shape'])*4));v0=np.frombuffer(raw,'u1').reshape(4,-1).T.copy().view('<u4').reshape(r['shape']);v0=(v0>>np.uint32(1))^(-(v0&1).astype('<u4'))
assert r['codec']=='morton-spatial';v0=np.cumsum(v0,axis=1,dtype='<u4')[:,rev]
U=np.frombuffer(base,'<u4').reshape(1,-1,3);restored=np.concatenate([U,U+np.cumsum(v0,axis=0,dtype='<u4')]).view('<f4');assert [H(x.tobytes())for x in restored]==r['frameSHA']
# Topology from pinned exact 55 native payload (same original topology).
parts=sorted((json.loads(x.read_text())for x in R.glob('v077-20261228-1730-actual-native55-payload-part*.json')),key=lambda x:x['part']);assert len(parts)==35 and [x['part']for x in parts]==list(range(1,36))
raw=zlib.decompress(base64.b64decode(''.join(x['data']for x in parts)));assert H(raw)=='8a89cf1a81bad30fc303ca512e287e340b151aa7bd55713c424ba78a727692ce'
p=json.loads(raw);row=p['manifest']['rows'][0]['trap'];f=next(x for x in p['files']if x['name']==row['f']);F=zlib.decompress(base64.b64decode(f['data']));assert H(F)==m['faceSHA']==row['fSHA']
O=P(sys.argv[1]if len(sys.argv)>1 else '/tmp/dual-trap0500');O.mkdir(parents=True,exist_ok=True);(O/'trap-faces.u32').write_bytes(F)
rows=[]
for e,h,q in zip(r['anglesReverse'],r['frameSHA'],restored):
 if e*2!=int(e*2):continue
 name=f'trap-{e:g}.f32';b=q.tobytes();assert H(b)==h;(O/name).write_bytes(b);rows.append({'angle':e,'sha':h,'bytes':len(b)})
(O/'trap-manifest.json').write_text(json.dumps({'scope':'exact sampled native poses, no extrapolation','faceSHA':H(F),'rows':rows,'sourceSHA':m['sourceSHA']},indent=2))
if '--all' in sys.argv:
 np.savez_compressed(O/'native-trap-p90-87-90-exact.npz',rest=X,sourceFaces=np.frombuffer(F,'<u4').reshape(-1,3).astype('int64'),classes=C,anglesDeg=np.array(r['anglesReverse'][::-1]),nodesWorldFloat32=restored[::-1])
print('all exact restored native frames',len(restored), 'selected',len(rows))
