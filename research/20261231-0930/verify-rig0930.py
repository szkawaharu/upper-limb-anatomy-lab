"""Verify the actual WebKit intermediate rig receipt and preserve prior values.
The sample check is not a geometrical or continuous-trajectory qualification."""
from pathlib import Path
import hashlib,json,zipfile,gzip,sys
import numpy as np
root=Path(sys.argv[1]);zip_path=Path(sys.argv[2]);expected_digest=sys.argv[3];artifact=int(sys.argv[4]);run=int(sys.argv[5])
H=lambda b:hashlib.sha256(b).hexdigest()
assert H(zip_path.read_bytes())==expected_digest
with zipfile.ZipFile(zip_path) as z:
 assert z.testzip() is None and z.namelist()==['receipt.json'];raw=z.read('receipt.json')
r=json.loads(raw);assert r['complete'] and not r.get('failure') and not r['errors'];assert len(r['rows'])==6 and len(r['returns'])==6 and len(r['independent'])==2
old_path=root/'repo/research/20261231-0030/rig-merged0030.json';old=json.load(open(old_path));out=dict(old)
def err(a,b):
 assert a.keys()==b.keys()
 return max(abs(float(x)-float(y)) for k in a for n in ['q','p','rest'] for x,y in zip(a[k][n],b[k][n]))
checks=[];new=[]
for x in r['rows']:
 a=x['requested'];k=f'{a:.12g}';b=x['bones'];assert x['actual']==x['pose']['elev']==a and x['pose']['plane']==90 and len(x['visible'])==17 and all(abs(np.linalg.norm(v['q'])-1)<1e-9 and all(np.isfinite(v[n]).all() for n in ['q','p','rest']) for v in b.values())
 if k in old:
  e=err(b,old[k]);assert e<=1e-12;checks.append({'angle':a,'maxAbs':e,'oldPreserved':True})
 else:out[k]=b;new.append(a)
assert sorted(new)==[1.2578125,1.2734375]
for x in r['returns']:
 y=next(o for o in r['rows'] if o['requested']==x['requested']);assert x['pose']==y['pose'] and x['visible']==y['visible'] and err(x['bones'],y['bones'])<=1e-12
assert all(x['maxAbs']<=1e-12 and x['bitwiseExact'] for x in r['independent'])
D=root/'results';(D/'rig-merged0930.json').write_text(json.dumps(out,indent=2));(D/'rig-next-receipt0930.json.gz').write_bytes(gzip.compress(raw,mtime=0))
q={'scope':__doc__,'run':run,'artifact':artifact,'zipSHA':H(zip_path.read_bytes()),'anchors':checks,'newAngles':new,'oldRigSHA':H(old_path.read_bytes()),'mergedRigSHA':H((D/'rig-merged0930.json').read_bytes()),'releaseReady':False};(D/'rig-next-proof0930.json').write_text(json.dumps(q,indent=2));print(q)
