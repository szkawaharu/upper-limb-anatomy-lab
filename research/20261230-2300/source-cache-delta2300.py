"""Exact source-only label cache append, never actual contact acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,sys,tempfile
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();root=Path(sys.argv[2]if len(sys.argv)>2 else '.');d=root/'work2300';p=d/'source-label-union2300.npz';q=d/'source-label-union-high2300.npz';delta=root/'work2300archive/source-cache-delta2300.npz';rec=delta.with_suffix('.json');a=np.load(p);base={tuple(map(int,k)):tuple(map(int,v))for k,v in zip(a['pairs'],a['labels'])}
if sys.argv[1]=='pack':
 b=np.load(q);assert str(a['meta'])==str(b['meta']);target={tuple(map(int,k)):tuple(map(int,v))for k,v in zip(b['pairs'],b['labels'])};assert all(target[k]==v for k,v in base.items());ks=sorted(set(target)-set(base));np.savez_compressed(delta,pairs=np.asarray(ks,'<u4'),labels=np.asarray([target[k]for k in ks],np.uint8),meta=str(a['meta']));r={'baseSHA':H(p),'deltaSHA':H(delta),'targetSHA':H(q),'basePairs':len(base),'newPairs':len(ks),'targetPairs':len(target),'targetReceipt':json.load(open(q.with_suffix('.json')))};rec.write_text(json.dumps(r,indent=2));print(r['newPairs'],delta.stat().st_size)
r=json.load(open(rec));assert H(p)==r['baseSHA'] and H(delta)==r['deltaSHA'];b=np.load(delta);assert str(a['meta'])==str(b['meta']);new={tuple(map(int,k)):tuple(map(int,v))for k,v in zip(b['pairs'],b['labels'])};assert not set(new)&set(base) and len(new)==r['newPairs'];base.update(new);ks=sorted(base);assert len(ks)==r['targetPairs']
with tempfile.TemporaryDirectory(dir='/tmp')as td:
 t=Path(td)/'union.npz';np.savez_compressed(t,pairs=np.asarray(ks,'<u4'),labels=np.asarray([base[k]for k in ks],np.uint8),meta=str(a['meta']));assert H(t)==r['targetSHA'];
 if q.exists():assert H(q)==H(t)
 else:q.write_bytes(t.read_bytes());q.with_suffix('.json').write_text(json.dumps(r['targetReceipt'],indent=2))
print('Verified exact source cache extension',len(ks))
