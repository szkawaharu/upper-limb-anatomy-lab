"""Independent trusted Chromium touch receipt verification; no physical
iOS or full-pose release claim. Compare same settled native CPU/GPU
readbacks and exact unsupported stock returns, actual payload uploads,
trusted input and per-phase lower-only transfer statistics."""
import json,hashlib,sys,numpy as np
from pathlib import Path
from PIL import Image,ImageDraw
P,T=map(Path,sys.argv[1:]);H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(P/'receipt.json'));w=json.load(open(P/'watchdog.json'));m=json.load(open(T/'manifest.json'));assert r['complete']and not r['releaseReady']and not r['errors']and w['state']=='renderer-exited-zero'
assert len(r['rows'])==1;row=r['rows'][0];assert not row['failures']and len(row['gestures'])==4 and len(row['fallback'])==4
e=[m['indices']]+[v[k]for v in m['endpoints']for k in ['high','low']]+[v for z in m['intervals']for v in z['coefficients']];expect=[x['sha256']for x in e]
assert row['uploads']['actualStaticBufferHashes']==row['uploads']['expectedStaticBufferHashes']==expect and len(expect)==28
for q in e:assert H((T/q['file']).read_bytes())==q['sha256']
verified=set()
def img(x):
 p=P/x['file'];a=np.array(Image.open(p).convert('RGBA'));assert H(a[::-1].tobytes())==x['cap']['sha'];assert not x['cap']['software']and not x['cap']['webgl2']and x['cap']['err']==0 and len(x['cap']['visible'])==17;verified.add(x['file']);return a[:,:,:3]
def diff(a,b):
 d=np.abs(a.astype('i2')-b.astype('i2')).max(2);return dict(pixels=int((d>0).sum()),over8=int((d>8).sum()),max=int(d.max()))
checks=[];pairs=[]
for typ in ['default-2axis','existing-1axis-plane90']:
 modes={q['mode']:q for q in row['gestures'] if q['type']==typ};a,b=[modes[z]for z in ['cpu','gpu']];assert len(a['gestures'])==len(b['gestures'])==(2 if typ=='default-2axis'else 3)
 if 'initial'in a:pairs.append((typ+' start',img(a['initial']),img(b['initial'])))
 for j,(x,y)in enumerate(zip(a['gestures'],b['gestures'])):
  for z in [x,y]:
   ev=z['trace']['events'];assert any(t['trusted']and t['type']=='touch'and t['kind']==('pointercancel'if typ!='default-2axis'and j==2 else 'pointerup')for t in ev)
   assert z['after']['state']['meta']['actual']==z['after']['state']['meta']['requested'] and not z['after']['state']['pointerCount'] and not z['after']['state']['direct']
  p=x['after']['state']['meta']['pose'];assert p==y['after']['state']['meta']['pose'];u,v=img(x['capture']),img(y['capture']);pairs.append((typ+' '+str(j),u,v))
  checks.append(dict(type=typ,gesture=j,angle=p['elev'],plane=p['plane'],cpuGuard=x['capture']['state']['guard'],gpuGuard=y['capture']['state']['guard'],pixelDifference=diff(u,v),cpuLowerStats=x['capture']['state']['stats'],gpuLowerStats=y['capture']['state']['stats']))
fallback=[]
for z in row['fallback']:
 a,b=img(z['stock']),img(z['gpu']);assert np.array_equal(a,b)and not z['gpu']['state']['guard']and not z['gpu']['state']['draws'];fallback.append(z['label'])
assert len(verified)==20
q=dict(scope=__doc__,profile=row['profile'],verifiedFrames=len(verified),verifiedStaticUploads=len(expect),checks=checks,exactUnsupportedFallback=fallback,releaseReady=False)
(P/'touch-proof0630.json').write_text(json.dumps(q,indent=2));print(row['profile'],'raw',len(verified),'fallback',fallback)
for x in checks:print(x['type'],x['gesture'],x['angle'],x['plane'],x['gpuGuard'],x['pixelDifference'],x['cpuLowerStats']['bytes'],x['gpuLowerStats']['bytes'])
out=Image.new('RGB',(720,260*len(pairs)),'white');d=ImageDraw.Draw(out)
for j,(n,a,b)in enumerate(pairs):
 for i,v in enumerate([a,b]):
  im=Image.fromarray(v);im.thumbnail((360,235));out.paste(im,(360*i,j*260+20));d.text((360*i+5,260*j+3),n+' '+['CPU','GPU'][i],fill='black')
out.save(P/'touch-montage0630.jpg',quality=88)
