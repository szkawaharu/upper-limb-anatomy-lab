from pathlib import Path
import hashlib,zipfile,json,gzip
import numpy as np
D=Path('work2330rig');p=D/'rig-next.zip';H=lambda b:hashlib.sha256(b).hexdigest();assert H(p.read_bytes())=='6638bf28aa9439c38078d55469f1b6f2edb0a19b08cc5087d2e2ff14127cef99'
with zipfile.ZipFile(p)as z:assert z.testzip()is None and z.namelist()==['receipt.json'];raw=z.read('receipt.json')
r=json.loads(raw);assert r['complete'] and not r['errors']and len(r['rows'])==11 and len(r['returns'])==5 and len(r['independent'])==4;old=json.load(open('work2230advance/rig-merged2230.json'));out=dict(old);checks=[];new=[]
for x in r['rows']:
 a=x['requested'];k=f'{a:.12g}';b=x['bones'];assert x['actual']==x['pose']['elev']==a and x['pose']['plane']==90 and len(x['visible'])==17 and all(abs(np.linalg.norm(v['q'])-1)<1e-9 for v in b.values())
 if k in old:
  assert set(b)==set(old[k]);err=max(abs(float(x)-float(y))for n in b for j in ['q','p','rest']for x,y in zip(b[n][j],old[k][n][j]));assert err<=1e-12;checks.append({'angle':a,'maxAbs':err,'oldPreserved':True})
 else:out[k]=b;new.append(a)
for x in r['returns']:
 y=next(o for o in r['rows']if o['requested']==x['requested']);assert x['pose']==y['pose'] and x['visible']==y['visible'];assert max(abs(float(a)-float(b))for k in x['bones']for j in ['q','p','rest']for a,b in zip(x['bones'][k][j],y['bones'][k][j]))<=1e-12
assert all(x['maxAbs']<=1e-12 and x['bitwiseExact'] for x in r['independent'])
(D/'rig-merged2330.json').write_text(json.dumps(out,indent=2));(D/'rig-next-receipt2330.json.gz').write_bytes(gzip.compress(raw,mtime=0));o={'scope':'New independently returned actual WebKit sampled rig only; old reference preserved, new angles not muscle/continuum/device qualification.','run':52770569395,'artifact':18250445001,'zipSHA':H(p.read_bytes()),'anchors':checks,'newAngles':new,'oldRigSHA':H(Path('work2230advance/rig-merged2230.json').read_bytes()),'mergedRigSHA':H((D/'rig-merged2330.json').read_bytes()),'releaseReady':False};(D/'rig-next-proof2330.json').write_text(json.dumps(o,indent=2));print(o)
