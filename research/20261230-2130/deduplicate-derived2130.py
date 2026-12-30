"""Only exact byte-identical completed-sample derived native shared pair
arrays. Keep canonical original and verify a separate lossless compressed
copy before removing duplicate files. Restore exact paths on demand."""
from pathlib import Path
import hashlib,collections,json,zstandard as zstd
D=Path('work2130storage');ps=[];H=lambda b:hashlib.sha256(b).hexdigest()
for root in ['work1930*','work2000*','work2030*']:
 for d in sorted(Path('.').glob(root)):
  proof=d/'endpoint-proof2000.json'
  if d.is_dir()and proof.is_file() and json.load(open(proof)).get('allPassedNumericalSample') is True:
   ps+=sorted(d.glob('prism-*-shared-pairs.u32'))
groups=collections.defaultdict(list)
for p in ps:
 if p.is_file()and not p.is_symlink():groups[(p.stat().st_size,H(p.read_bytes()))].append(p)
rows=[]
for(size,sha),v in groups.items():
 if len(v)<2:continue
 src=v[0].read_bytes();assert len(src)==size and H(src)==sha
 b=zstd.ZstdCompressor(level=7).compress(src);f=D/(sha+'.zst');f.write_bytes(b);assert H(zstd.ZstdDecompressor().decompress(f.read_bytes()))==sha
 row={'size':size,'sha256':sha,'canonical':str(v[0]),'compressed':str(f),'compressedSHA256':H(b),'duplicates':[str(x)for x in v[1:]],'deleted':[]};rows.append(row)
 (D/'duplicate-manifest2130.json').write_text(json.dumps({'scope':__doc__,'groups':rows},indent=2))
 for p in v[1:]:
  assert p.is_file() and not p.is_symlink()and p.stat().st_size==size and H(p.read_bytes())==sha
  p.unlink();row['deleted'].append(str(p));(D/'duplicate-manifest2130.json').write_text(json.dumps({'scope':__doc__,'groups':rows},indent=2))
print('duplicate bytes removed',sum(r['size']*len(r['deleted'])for r in rows),'separate backup bytes',sum(Path(r['compressed']).stat().st_size for r in rows),'groups',len(rows))
