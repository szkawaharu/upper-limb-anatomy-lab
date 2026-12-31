"""Exact checkpoint restoration for nested H3 active material programs.
Save only passing numerical artificial fields, not a failed shape.
Exact source coarse checkpoint hashes remain required. A fraction
<1 is not an actual pose. Full-domain and actual display gates remain."""
from pathlib import Path
import numpy as np,json,hashlib,time,sys,io
H=lambda b:hashlib.sha256(b).hexdigest();R=Path(__file__).resolve().parent;G=Path('../grid0700')
cmd,tag=sys.argv[1:];p=G/(tag+'-scaffold.npz');j=p.with_suffix('.json');m=R/(tag+'-scaffold-recovery0830.json')
def verify(a,b):
 q=json.loads(b);assert H(a)==q['fileSHA']and not q['releaseReady'];z=np.load(io.BytesIO(a))
 if tag in ['lat135-g0-nested-active0800','lat135-g0-nested-priority0800']:
  x=q['metrics'];assert not(x['badTets']or x['localMonotoneBadTets']) and H(z['activeField'].tobytes())==q['fieldSHA'];assert q['sourceGroups']==list(range(7))
 elif tag=='lat135-g0-nested-mask0800':
  x=q['metrics'];r=json.load(open(R/(tag+'.json')));p0=json.load(open(R/(tag+'-exact-retained-injectivity.json')));p1=json.load(open(R/(tag+'-exact-material.json')))
  assert q['fraction']==1 and not x['badTets'] and H(z['activeField'].tobytes())==q['fieldSHA'] and r['reached']==1 and p0['allPassed'] and p1['allPassed'] and p0['fieldSHA']==p1['fieldSHA']==r['fieldSHA'] and p0['fileSHA']==p1['fileSHA']==r['fileSHA']
 elif tag in ['lat135-h3-joined-slide0800','lat135-h3-joined-bidirectional0800','h3-forward-seed0800','lat135-h3-joined-bidirectional-priority0830']:
  x=q['metrics'];assert not(x['badTets']or x['localMonotoneBadTets']or x['boneGuard']['violations']or x['boneGuard']['uncertain']or x['guard']['patchGapCount']or x['guard']['signedDepthCount']) and H(z['activeField'].tobytes())==q['fieldSHA'];assert q['sourceGroups']==[7,8] and not q['metrics'].get('reciprocalProxy',{}).get('violations',0)
 elif tag=='lat135-h3-coupled-fixed0800':
  assert [H(z['activeField'+str(k)].tobytes())for k in [7,8]]==q['fieldSHAs'] and not q['metrics']['cross']['violations'];assert all(not(x['badTets']or x['localMonotoneBadTets']or x['boneGuard']['violations']or x['boneGuard']['uncertain'])for x in q['metrics']['groups'])
 else:raise ValueError(tag)
 return q
if cmd=='pack':
 for _ in range(30):
  a=p.read_bytes();b=j.read_bytes();q=json.loads(b)
  if H(a)==q['fileSHA']:break
  time.sleep(.1)
 else:raise RuntimeError('checkpoint race')
 q=verify(a,b);parts=[]
 for k in range(0,len(a),180000):
  v=a[k:k+180000];f=R/(tag+f'-scaffold0830.part{k//180000:02d}');f.write_bytes(v);parts.append(dict(name=f.name,bytes=len(v),sha256=H(v)))
 m.write_text(json.dumps(dict(scope=__doc__,tag=tag,fraction=q['fraction'],seedFileSHA=q['seedFileSHA'],originalFileSHA=H(a),originalMetadataSHA=H(b),originalMetadata=b.decode(),parts=parts,releaseReady=False),indent=2));print('packed',tag,q['fraction'],len(a),len(parts))
elif cmd=='restore':
 q=json.load(open(m));a=b''.join((R/x['name']).read_bytes()for x in q['parts']);b=q['originalMetadata'].encode();assert H(a)==q['originalFileSHA']and H(b)==q['originalMetadataSHA']and all(H((R/x['name']).read_bytes())==x['sha256']for x in q['parts']);verify(a,b);G.mkdir(exist_ok=True);p.write_bytes(a);j.write_bytes(b);print('restored',tag,q['fraction'])
else:raise ValueError(cmd)
