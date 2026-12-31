"""Lossless compact intergroup witness ledger; typed arrays retain every
exact ID and Float64 separating-axis proposal, not repeated JSON keys."""
from pathlib import Path
import gzip,json,hashlib,numpy as np,sys
D=Path('research/20261231-1000');R=Path('../grid1000');H=lambda b:hashlib.sha256(b).hexdigest();rows=[]
def can(x):return H(json.dumps(x,sort_keys=True,separators=(',',':')).encode())
def unpack(z):
 z={k:z[k]for k in z.files};m=json.loads(str(z['meta']));w=[]
 for i in range(len(z['child'])):
  ok=bool(z['hasAxis'][i]);w.append({'child':z['child'][i].tolist(),'childVertices':z['vertices'][i].tolist(),'parents':z['parents'][i].tolist(),'groups':z['groups'][i].tolist(),'actualType':str(z['types'][i]),'separatingAxis':z['axes'][i].tolist()if ok else None,'minimumSATPushMm':float(z['push'][i])if ok else None})
 return {**m,'witnesses':w}
if sys.argv[1]=='pack':
 for variant in ['original','contact']:
  for m in ['fixed','slide']:
   p=R/(f'part90-{m}'if variant=='original'else f'part90-contact-{m}')/'intergroup-witness.json.gz';q=json.load(gzip.open(p));w=q.pop('witnesses');orig={**q,'witnesses':w};f=D/f'ledger-{m}-{variant}1000.npz'
   np.savez_compressed(f,meta=json.dumps(q,sort_keys=True),child=np.array([r['child']for r in w],'<u4'),vertices=np.array([r['childVertices']for r in w],'<u4'),parents=np.array([r['parents']for r in w],'<u4'),groups=np.array([r['groups']for r in w],np.uint8),types=np.array([r['actualType']for r in w]),axes=np.array([r['separatingAxis']if r['separatingAxis'] is not None else [0,0,0]for r in w],'<f8'),push=np.array([r['minimumSATPushMm']or 0 for r in w],'<f8'),hasAxis=np.array([r['separatingAxis']is not None for r in w],bool))
   chk=unpack(np.load(f));assert can(chk)==can(orig);b=f.read_bytes();parts=[]
   for j,k in enumerate(range(0,len(b),180000)):
    t=b[k:k+180000];d=D/f'{f.stem}.part{j:02d}';d.write_bytes(t);parts.append({'file':d.name,'bytes':len(t),'sha256':H(t)})
   rows.append({'mode':m,'variant':variant,'file':f.name,'parts':parts,'sha256':H(b),'canonicalWitnessSHA':can(orig),'parents':len(w),'bytes':f.stat().st_size,'originalGzipBytes':p.stat().st_size,'summary':q})
 (D/'intergroup-ledger-compact1000.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2));print([(x['mode'],x['variant'],x['parents'],x['bytes'])for x in rows])
else:
 for r in json.load(open(D/'intergroup-ledger-compact1000.json'))['rows']:
  f=D/r['file'];pieces=[]
  for z in r['parts']:
   b=(D/z['file']).read_bytes();assert len(b)==z['bytes']and H(b)==z['sha256'];pieces.append(b)
  b=b''.join(pieces);assert H(b)==r['sha256'];import io;q=unpack(np.load(io.BytesIO(b)));assert can(q)==r['canonicalWitnessSHA'];n=R/(f'part90-{r["mode"]}'if r['variant']=='original'else f'part90-contact-{r["mode"]}');n.mkdir(exist_ok=True);(n/'intergroup-witness.json.gz').write_bytes(gzip.compress(json.dumps(q,separators=(',',':')).encode(),mtime=0))
