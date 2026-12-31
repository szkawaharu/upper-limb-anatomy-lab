"""Verify actual raw readbacks and measure extra guard switch changes against
a tiny stock-only pose change. No claim that a visual switch is physically
acceptable; a large difference blocks seamless integration."""
import json,hashlib,sys
from pathlib import Path
import numpy as np
from PIL import Image,ImageDraw
P=Path(sys.argv[1]);T=Path(sys.argv[2]);H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(P/'receipt.json'));m=json.load(open(T/'manifest.json'));w=json.load(open(P/'watchdog.json'));assert r['complete']and not r['errors']and not r['releaseReady']and w['state']=='renderer-exited-zero'
expect=[m['indices']['sha256']]
for e in m['endpoints']:expect +=[e['high']['sha256'],e['low']['sha256']]
for e in m['intervals']:expect.extend(x['sha256']for x in e['coefficients'])
assert r['uploads']['actualStaticBufferHashes']==r['uploads']['expectedStaticBufferHashes']==expect
for x in [m['indices']]+[e[k]for e in m['endpoints']for k in ['high','low']]+[x for e in m['intervals']for x in e['coefficients']]:assert H((T/x['file']).read_bytes())==x['sha256']
F={q['name']:q for q in r['frames']};A={}
for n,f in F.items():
 a=np.array(Image.open(P/(n+'.png')).convert('RGBA'));assert H(a[::-1].tobytes())==f['capture']['sha'];A[n]=a[:,:,:3];assert f['capture']['err']==0 and not f['capture']['software']and not f['capture']['webgl2']and len(f['visible'])==17
for x,y in [('stock-out','gpu-out'),('gpu-in','gpu-return'),('stock-in','stock-return')]:assert np.array_equal(A[x],A[y]) and all(F[x][k]==F[y][k]for k in ['camera','bones','fullPose','visible'])
for x,y in [('stock-in','gpu-in'),('stock-out','gpu-out')]:assert all(F[x][k]==F[y][k]for k in ['camera','bones','fullPose','visible'])
def diff(x,y):
 a=np.abs(A[x].astype('i2')-A[y].astype('i2')).max(2);return dict(changed=int((a>0).sum()),over8=int((a>8).sum()),over32=int((a>32).sum()),max=int(a.max()),mean=float(a.mean()))
q=dict(scope=__doc__,group=r['group'],inside=r['inside'],outside=r['outside'],staticUploads=len(expect),stockChange=diff('stock-in','stock-out'),guardEnabledChange=diff('gpu-in','gpu-out'),samePoseModelChange=diff('stock-in','gpu-in'),exactOutsideStockAndReturns=True,releaseReady=False)
(P/'boundary-proof0630.json').write_text(json.dumps(q,indent=2));print(q)
out=Image.new('RGB',(740,660),'white');d=ImageDraw.Draw(out)
for j,names in enumerate([['stock-in','stock-out'],['gpu-in','gpu-out']]):
 for i,n in enumerate(names):
  im=Image.fromarray(A[n]);im.thumbnail((370,310));out.paste(im,(i*370,j*330+20));d.text((i*370+5,j*330+3),n,fill='black')
out.save(P/'boundary-montage0630.jpg',quality=90)
