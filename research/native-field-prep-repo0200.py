"""Reconstruct the exact browser-runtime pack from durable Git research
recovery data, not a second copy of the 6.8MB basis. Checks archive,
sparse-row and output array identities against the local validated manifest.
Run from repository checkout; no network, no product modification."""
from pathlib import Path
import hashlib,json,numpy as np,sys
root=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/native-lat-field0200');root.mkdir(parents=True,exist_ok=True);R=Path('research');P0=R/'20261230-0000';P3=R/'20261230-0030';P1=R/'20261230-0100';P13=R/'20261230-0130';P23=R/'20261229-2330';P2=R/'20261230-0200';H=lambda b:hashlib.sha256(b).hexdigest()
def checked(p,h):
 z=p.read_bytes();assert H(z)==h,p;return z
parts=json.load(open(P0/'parametric-basis-parts0000.json'));z=b''.join(checked(P0/f['name'],f['sha256'])for f in parts['parts']);assert H(z)==parts['sha256']=='66cbb62e7079b3733b6c51a9a39d2c4567a8dbb5f9cdd6e5b7abbeb951570504'
import io
base=np.load(io.BytesIO(z));W=base['W'];fi=base['fixed'];patch=np.load(io.BytesIO(checked(P3/'basis-sparse-replace0030.npz','624aaa36fc66d4aded4cd5004e7b7f6b167b13293e162d8c5a84117aa831d249')));W[patch['index']]=patch['W'];assert H(W.tobytes())=='9805e965e0f410519c10320bc326fdbe30273d7a83641325728ff4106e30b1be';assert H(fi.tobytes())=='a9f6624f9bf627c9fb00403c4005ebab664d867cc2a93cb9e32b9f9b8a40e18c'
orig=np.load(io.BytesIO(checked(P0/'guarded-hinge-combined0000.npz','2af951bf147b301facd3bd9dfcaae85e358f775e64d187fdded46377208c3f80')))
native=np.load(io.BytesIO(checked(P23/'native-lat-source2330.npz','e497ca916dd6dc635b65f0050b39409d13deca011c44956e4269fe9ff1196828')));s=json.loads(checked(P23/'native-source-supports2330.json','25613b04332007e2e0baf999e9ebd1d21a2b6ea5ba53d88e398e9951f6f2b82f'));keys=[0,7,8,9];idx=np.concatenate([np.flatnonzero(native['labels']==k)for k in keys]);Y=np.concatenate([orig[f'positions{k}']for k in keys]);X=native['X'][idx];owners=np.concatenate([np.asarray(s['sheet'][str(k)]['owners'],int)for k in keys]);assert len(fi)==len(owners)==877
expected=json.load(open(P2/'native-field-manifest0200.json'));files={}
def save(name,a,dtype):
 a=np.ascontiguousarray(a,dtype=dtype);b=a.tobytes();f=expected['files'][name];assert H(b)==f['sha256'] and list(a.shape)==f['shape'] and a.dtype.str==f['dtype'],name;(root/f['file']).write_bytes(b);files[name]=f
save('Y',Y,'<f8');save('W',W,'<f8');save('X',X,'<f8');save('pins',fi,'<u4');save('owners',owners,'<u4');save('sourceIndex',idx,'<u4');save('sourceFloat32',native['X']*.00555,'<f4');save('faces',native['F'],'<u4')
for name,p in [('D',P3/'continuous-velocity0030.npz'),('r3',P3/'reserve3-correction0030.npz'),('e2',P3/'extension2-quadratic0030.npz'),('e3',P3/'extension3-delta-quadratic0030.npz'),('r4',P1/'reserve4-linear-delta0100.npz'),('e87',P1/'extension87-local-ramp0100.npz'),('r5',P13/'reserve5-ramp-delta0130.npz'),('r6',P13/'reserve6-local-delta0130.npz'),('r8',P13/'reserve8-bone-ramp-delta0130.npz')]:
 a=np.load(p)
 for k in a.files:save(name+'_'+k,a[k],'<u4' if k=='index' else '<f8')
save('bulk',np.load(P1/'sheet7-volume-seed87-velocity0100.npz')['velocity'],'<f8')
assert files==expected['files'];assert expected['bulkOffset']==len(orig['positions0'])
rig=json.load(open(P13/'p87-90-native0130.json'))['rows'];known={str(z['elev']):z['bones']for z in rig if z['elev']>=87 and float((90-z['elev'])*32).is_integer()};assert len(known)==97
assert next(z['bones']for z in rig if z['elev']==90)==expected['bones90']
(root/'manifest.json').write_text(json.dumps(expected,separators=(',',':')));(root/'expected-bones.json').write_text(json.dumps(known,separators=(',',':')));print('exact runtime arrays',len(files),'known calibrated sample poses',len(known))
