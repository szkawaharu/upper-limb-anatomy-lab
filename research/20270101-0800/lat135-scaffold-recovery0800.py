"""Atomic copy of the latest completed *numerically passing optimizer
scaffold* (artificial fraction, not actual anatomical motion). Store exact
NPZ bytes in chunks and metadata with digests to resume same solver,
never failed fields or new source assignments. No release claim."""
from pathlib import Path
import json,hashlib,time,sys
H=lambda b:hashlib.sha256(b).hexdigest();G=Path('../grid0700');R=Path(__file__).resolve().parent;cmd=sys.argv[1];tags=sys.argv[2:];assert tags
for tag in tags:
 p=G/(tag+'-scaffold.npz');j=G/(tag+'-scaffold.json');m=R/(tag+'-scaffold-recovery0800.json')
 if cmd=='pack':
  for _ in range(20):
   a=p.read_bytes();b=j.read_bytes();q=json.loads(b)
   if H(a)==q['fileSHA']:break
   time.sleep(.1)
  else:raise RuntimeError('could not obtain coherent checkpoint')
  assert q['scope']=='Numerical optimizer scaffold only, never a measured pose or accepted body geometry.'and not q['releaseReady']and not q['metrics']['badTets'] and not q['metrics']['monotoneBadTets']
  assert not q['metrics'].get('guard',{}).get('patchGapCount',0) and not q['metrics'].get('guard',{}).get('signedDepthCount',0)
  assert not q['metrics'].get('boneGuard',{}).get('violations',0)and not q['metrics'].get('boneGuard',{}).get('uncertain',0) and not q['metrics'].get('reciprocalProxy',{}).get('violations',0)
  parts=[]
  for k in range(0,len(a),180000):
   z=a[k:k+180000];f=R/(tag+f'-scaffold0800.part{k//180000:02d}');f.write_bytes(z);parts.append(dict(name=f.name,bytes=len(z),sha256=H(z)))
  # Remove only superseded duplicate chunks in the new research output.
  for f in R.glob(tag+'-scaffold0800.part*'):
   if f.name not in {q['name']for q in parts}:f.unlink()
  v=dict(scope=__doc__,tag=tag,originalFileSHA=H(a),originalMetadataSHA=H(b),originalMetadata=b.decode(),parts=parts,fraction=q['fraction'],releaseReady=False);m.write_text(json.dumps(v,indent=2));print('packed',tag,q['fraction'],len(a),len(parts))
 elif cmd=='restore':
  v=json.load(open(m));a=b''.join((R/q['name']).read_bytes()for q in v['parts']);b=v['originalMetadata'].encode()
  assert H(a)==v['originalFileSHA']and H(b)==v['originalMetadataSHA'];assert all(H((R/q['name']).read_bytes())==q['sha256']for q in v['parts'])
  G.mkdir(exist_ok=True);p.write_bytes(a);j.write_bytes(b);print('restored',tag,v['fraction'])
 else:raise SystemExit('pack or restore')
