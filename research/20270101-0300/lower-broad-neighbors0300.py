"""Verified original CPU source replay at previously measured stock
WebKit broad angles. Actual neighbors are stock, not the separately
developed source-conforming candidates; no release claim."""
from pathlib import Path
import json,numpy as np,hashlib,sys
G=Path('../grid0300');P=Path('/tmp/stock-broad0300');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'receipt.json'));assert r['allPassed']and len(r['source'])==17
for angle in [30,60,90,171]:
 p=next(x for x in r['poses']if x['angle']==angle);rows=[]
 for v in r['source']:
  k=v['id']
  if k=='v59TrapLower':continue
  def check(f,base,typ):
   q=base/f['name'];b=q.read_bytes();assert H(b)==f['sha'];return dict(path=str(q),hash=f['sha'],dtype=typ)
  ff=check(v['files']['faces'],P/'reference','<u4');N=Path(ff['path']).stat().st_size//12;pa=np.arange(N,dtype='<u4');pn=G/f'lower-broad-{k}-parents.u32';pa.tofile(pn)
  files=dict(faces=ff,parents=dict(path=str(pn),hash=H(pa.tobytes()),dtype='<u4'),positions=check(p['files'][k],P,'<f4'),source=check(v['files']['rest'],P/'reference','<f4'),**{'source-faces':ff})
  rows.append(dict(id=k,kind='stock',muscle=k,angles=[angle],sourceUnits='world',files=files))
 q=dict(scope=__doc__,angle=angle,rig=p['meta']['bones'],neighbors=rows,releaseReady=False);(G/f'lower-broad-neighbors-{angle}-0300.json').write_text(json.dumps(q,indent=2))
print('Same source 17 and all measured previous poses verified')
