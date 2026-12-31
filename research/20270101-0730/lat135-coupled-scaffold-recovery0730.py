"""Recover the exact coupled *passing numerical artificial stage*, not
an accepted actual pose. Verify both fields and all proxy gates.
Never use failed endpoint coordinates as next initial geometry."""
from pathlib import Path
import json,hashlib,time,sys,numpy as np,io
H=lambda b:hashlib.sha256(b).hexdigest()
G=Path('../grid0700');R=Path(__file__).resolve().parent;tag='lat135-coupled-fixed0730';p=G/(tag+'-scaffold.npz');j=G/(tag+'-scaffold.json');m=R/(tag+'-scaffold-recovery.json')
def verify(a,b):
 q=json.loads(b);assert H(a)==q['fileSHA'] and not q['releaseReady'] and q['ledgerSHA']==H((R/'lat135-cross-separator-ledger0730.json.gz').read_bytes());z=np.load(io.BytesIO(a));assert [H(z[f'field{k}'].tobytes())for k in [7,8]]==q['fieldSHAs']
 assert not q['metrics']['cross']['violations']
 for x in q['metrics']['groups']:assert not any([x['badTets'],x['monotoneBadTets'],x['boneGuard']['violations'],x['boneGuard']['uncertain'],x['guard']['patchGapCount'],x['guard']['signedDepthCount']])
 return q
if sys.argv[1]=='pack':
 for _ in range(20):
  a=p.read_bytes();b=j.read_bytes();q=json.loads(b)
  if H(a)==q['fileSHA']:break
  time.sleep(.1)
 else:raise RuntimeError('checkpoint race')
 q=verify(a,b);parts=[]
 for k in range(0,len(a),180000):
  z=a[k:k+180000];f=R/(tag+f'-scaffold.part{k//180000:02d}');f.write_bytes(z);parts.append(dict(name=f.name,bytes=len(z),sha256=H(z)))
 m.write_text(json.dumps(dict(scope=__doc__,fraction=q['fraction'],originalFileSHA=H(a),originalMetadataSHA=H(b),originalMetadata=b.decode(),parts=parts,releaseReady=False),indent=2));print('packed coupled',q['fraction'],len(a),len(parts))
elif sys.argv[1]=='restore':
 q=json.load(open(m));a=b''.join((R/x['name']).read_bytes()for x in q['parts']);b=q['originalMetadata'].encode();assert H(a)==q['originalFileSHA'] and H(b)==q['originalMetadataSHA'] and all(H((R/x['name']).read_bytes())==x['sha256']for x in q['parts']);verify(a,b);G.mkdir(exist_ok=True);p.write_bytes(a);j.write_bytes(b);print('restored coupled',q['fraction'])
else:raise ValueError('pack or restore')
