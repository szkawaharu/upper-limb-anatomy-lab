"""Only exact byte duplicates of completed derived shared-pair and
linear sweep index arrays. Keep canonical original and independent
lossless verified zstd backup before removing each duplicate. Never
touch input/unique/restore data; exact missing path recoverable."""
from pathlib import Path
import hashlib,collections,json,zstandard as zstd
D=Path('work2130storage');M=D/'duplicate-manifest2130.json';o=json.load(open(M));H=lambda b:hashlib.sha256(b).hexdigest()
c=json.load(open('work2200interp/dedup-candidates2200.json'));n=0
for g in c:
 v=[Path(x)for x in g['files']]
 if all(p.name.endswith('shared-pairs.u32')for p in v):
  # all from frozen previous cycle, including separately rejected candidate, whose proof/receipts remain.
  v=[p for p in v if p.exists()and not p.is_symlink()and ((p.parent/'endpoint-proof2000.json').exists() or p.parent.name in ['work2130higher','work2130bonefix'] or (p.parent/'prism-fixed-contact.json').exists() and (p.parent/'prism-slide-contact.json').exists())]
 elif all(p.name=='faces.u32' for p in v):
  v=[p for p in v if p.exists()and not p.is_symlink()and p.parent.name.startswith('linear-') and (p.parent/'receipt.json').exists() and (p.parent/'dimension.json').exists()]
 else:continue
 if len(v)<2:continue
 sha=g['sha'];size=g['size'];assert all(H(p.read_bytes())==sha and p.stat().st_size==size for p in v)
 row=next((r for r in o['groups']if r['sha256']==sha and r['size']==size),None)
 if row is None:
  raw=v[0].read_bytes();b=zstd.ZstdCompressor(level=7).compress(raw);p=D/(sha+'.zst');p.write_bytes(b);assert H(zstd.ZstdDecompressor().decompress(p.read_bytes()))==sha
  row={'size':size,'sha256':sha,'canonical':str(v[0]),'compressed':str(p),'compressedSHA256':H(b),'duplicates':[],'deleted':[]};o['groups'].append(row)
 canonical=Path(row['canonical']);assert canonical.exists()and H(canonical.read_bytes())==sha
 b=Path(row['compressed']).read_bytes();assert H(b)==row['compressedSHA256'] and H(zstd.ZstdDecompressor().decompress(b))==sha
 for p in v:
  if str(p)==row['canonical']:continue
  if str(p) not in row['duplicates']:row['duplicates'].append(str(p))
  M.write_text(json.dumps(o,indent=2));assert H(p.read_bytes())==sha
  p.unlink();row['deleted'].append(str(p));n+=size;M.write_text(json.dumps(o,indent=2))
print('additional exact dup bytes',n,'total',sum(x['size']*len(x['deleted'])for x in o['groups']))
