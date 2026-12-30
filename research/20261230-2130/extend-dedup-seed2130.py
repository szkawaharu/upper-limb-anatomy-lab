"""Extend completed research output dedup using existing verified content
backup. Exact duplicated derived native shared-pair arrays only."""
from pathlib import Path
import hashlib,collections,json,zstandard as zstd
D=Path('work2130storage');M=D/'duplicate-manifest2130.json';o=json.load(open(M));H=lambda b:hashlib.sha256(b).hexdigest();ps=[]
for d in sorted(Path('.').glob('work2100a*')):
 p=d/'endpoint-proof2000.json'
 if p.is_file()and json.load(open(p)).get('allPassedNumericalSample'):ps+=list(d.glob('prism-*-shared-pairs.u32'))
for name,proof in [('work2130seedfix','endpoint-proof2000.json'),('work2100forward','fixed-endpoint-proof2100.json'),('work2100forwardfix','paired-endpoint-proof2100.json'),('work2100idealruntime','actual-idealowner-midpoint-proof2100.json'),('work2100idealqa1_05078125','idealowner-quarter-proof2100.json')]:
 d=Path(name)
 if (d/proof).exists():ps+=list(d.glob('prism-*-shared-pairs.u32'))
g=collections.defaultdict(list)
for p in ps:
 if p.is_file()and not p.is_symlink():g[(p.stat().st_size,H(p.read_bytes()))].append(p)
new=0
for(size,sha),v in g.items():
 row=next((x for x in o['groups']if x['sha256']==sha and x['size']==size),None)
 if row is None:
  if len(v)<2:continue
  raw=v[0].read_bytes();b=zstd.ZstdCompressor(level=7).compress(raw);p=D/(sha+'.zst');p.write_bytes(b);assert H(zstd.ZstdDecompressor().decompress(p.read_bytes()))==sha
  row={'size':size,'sha256':sha,'canonical':str(v[0]),'compressed':str(p),'compressedSHA256':H(b),'duplicates':[],'deleted':[]};o['groups'].append(row)
 p=Path(row['compressed']);b=p.read_bytes();assert H(b)==row['compressedSHA256']and H(zstd.ZstdDecompressor().decompress(b))==sha
 for p in v:
  if str(p)==row['canonical']:continue
  if str(p)not in row['duplicates']:row['duplicates'].append(str(p))
  M.write_text(json.dumps(o,indent=2))
  assert p.is_file()and not p.is_symlink()and H(p.read_bytes())==sha;p.unlink();row['deleted'].append(str(p));new+=size;M.write_text(json.dumps(o,indent=2))
print('more duplicate bytes',new,'total',sum(x['size']*len(x['deleted'])for x in o['groups']))
