"""Exact recovery of selected original-source reciprocal proxy guide.
Source witness guide, not failed endpoint geometry."""
from pathlib import Path
import gzip,json,hashlib,sys
H=lambda b:hashlib.sha256(b).hexdigest();R=Path(__file__).resolve().parent;G=Path('../grid0700');p=R/'joined-slide-reciprocal-guide0800.json.gz';m=R/'joined-slide-reciprocal-guide0800-parts.json'
if sys.argv[1]=='pack':
 a=p.read_bytes();raw=gzip.decompress(a);q=json.loads(raw);assert len(q['rows'])==8 and q['sourceGroups']==[7,8] and q['mode']=='slide';parts=[]
 for k in range(0,len(a),180000):
  b=a[k:k+180000];f=R/f'joined-slide-reciprocal-guide0800.part{k//180000:02d}';f.write_bytes(b);parts.append(dict(name=f.name,bytes=len(b),sha256=H(b)))
 m.write_text(json.dumps(dict(scope=__doc__,rawSHA=H(raw),gzipSHA=H(a),parts=parts,sourceWitnesses=sum(x['uniqueCells']for x in q['rows']),releaseReady=False),indent=2));print('packed',len(a),len(parts))
elif sys.argv[1]=='restore':
 q=json.load(open(m));a=b''.join((R/x['name']).read_bytes()for x in q['parts']);assert H(a)==q['gzipSHA'] and all(H((R/x['name']).read_bytes())==x['sha256']for x in q['parts']);b=gzip.decompress(a);assert H(b)==q['rawSHA'];G.mkdir(exist_ok=True);(G/'joined-slide-reciprocal-guide0800.json').write_bytes(b);print('restored',q['sourceWitnesses'],q['rawSHA'])
else:raise ValueError(sys.argv[1])
