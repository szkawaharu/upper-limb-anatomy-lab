"""Reconstruct prior four exact endpoint meshes and guarded/static source
target variants using compact exact F32 deltas, no duplicate full assets."""
from pathlib import Path
import hashlib,json,numpy as np,sys
H=lambda b:hashlib.sha256(b).hexdigest()
D=Path(sys.argv[1]if len(sys.argv)>1 else '/tmp/four90-0330');O=Path(sys.argv[2]if len(sys.argv)>2 else '/tmp/four90-strong0400');O.mkdir(exist_ok=True)
R=Path('research');cfg=json.loads((D/'four90.json').read_text());out=[]
base={r['kind']:r for r in cfg['rows']}
for r in cfg['rows']:
 for k,sha in [('v','vSHA'),('f','fSHA')]:
  b=(D/r[k]).read_bytes();assert H(b)==r[sha];(O/r[k]).write_bytes(b)
 out.append(r)
def patch(kind,variant,fn,sha,k0='index',k1='position'):
 r=base[kind];d=Path(fn).read_bytes();assert H(d)==sha;z=np.load(fn);idx=z[k0];p=z[k1];a=np.frombuffer((D/r['v']).read_bytes(),'<f4').reshape(-1,3).copy();assert idx.ndim==1 and p.shape==(len(idx),3) and len(np.unique(idx))==len(idx) and idx.min()>=0 and idx.max()<len(a)
 a[idx]=p;raw=a.tobytes();file=variant+'.f32';(O/file).write_bytes(raw);rr={**r,'kind':variant,'v':file,'vSHA':H(raw),'deltaSHA':sha};out.append(rr)
p3=R/'20261230-0330';p4=R/'20261230-0400'
for k in ['mid','post']:patch(k,k+'G',p3/'edge-guarded-delta0330.npz','6129cc8155feaedf155ca333f52d8570103eb3506411c138455ac2464051780d',k+'Index',k+'Position')
patch('trap','trapG',p4/'trap-edge-guarded-0.75-0400.npz','b6a944bef4590088499521f77f67b8dc63a7a890412d7cc80138bf4d5ec56954')
patch('trap','trapS',p4/'divfree100-cumulative-0.35-0400.npz','de893ac4f877919bd2fe54bf514328cde12961c3ec6a8662d34d65ddad22ee59')
assert len(out)==8
(O/'four90.json').write_text(json.dumps({'rig':cfg['rig'],'rows':out},separators=(',',':')));print([(r['kind'],r['vSHA'])for r in out])
