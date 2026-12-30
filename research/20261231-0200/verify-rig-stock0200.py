from pathlib import Path
import hashlib,zipfile,json,gzip,sys
import numpy as np
from PIL import Image,ImageDraw
D=Path('work0200rig');p=D/'rig-stock0200.zip';H=lambda b:hashlib.sha256(b).hexdigest();expected=sys.argv[1];assert H(p.read_bytes())==expected
A=D/'extracted';A.mkdir(exist_ok=True)
with zipfile.ZipFile(p)as z:
 assert z.testzip()is None and all(Path(n).name==n for n in z.namelist());z.extractall(A);raw=z.read('receipt.json')
r=json.loads(raw);assert r['rigComplete']and not r['errors'] and len(r['rows'])==10 and len(r['returns'])==5 and len(r['independent'])==4
oldpath=Path('work0700/repo/research/20261231-0030/rig-merged0030.json');old=json.load(open(oldpath));out=dict(old);checks=[];new=[]
for x in r['rows']:
 a=x['requested'];k=f'{a:.12g}';b=x['bones'];assert x['actual']==x['pose']['elev']==a and x['pose']['plane']==90 and len(x['visible'])==17 and all(abs(np.linalg.norm(v['q'])-1)<1e-9 for v in b.values())
 if k in old:
  assert set(b)==set(old[k]);err=max(abs(float(x)-float(y))for n in b for j in ['q','p','rest']for x,y in zip(b[n][j],old[k][n][j]));assert err<=1e-12;checks.append({'angle':a,'maxAbs':err,'oldPreserved':True})
 else:out[k]=b;new.append(a)
for x in r['returns']:
 y=next(o for o in r['rows']if o['requested']==x['requested']);assert x['pose']==y['pose']and x['visible']==y['visible'];assert max(abs(float(a)-float(b))for k in x['bones']for j in ['q','p','rest']for a,b in zip(x['bones'][k][j],y['bones'][k][j]))<=1e-12
assert all(x['maxAbs']<=1e-12 and x['bitwiseExact']for x in r['independent'])
(D/'rig-merged0200.json').write_text(json.dumps(out,indent=2))
# Each full RGBA screenshot verifies the WebKit readPixels identity, not mere PNG bytes.
rows=[];ims=[]
for x in r.get('stockFrames',[]):
 a=x['angle'];yaw=x['yaw'];c=x['capture'];fn=A/f'stock-{a:g}-{yaw}.png';im=np.asarray(Image.open(fn).convert('RGBA'));assert im.shape==(c['h'],c['w'],4) and H(im[::-1].tobytes())==c['sha'] and c['err']==0 and x['fullPose']['elev']==a and x['fullPose']['plane']==90 and len(x['visible'])==17
 rows.append({'angle':a,'yaw':yaw,'rgbaSHA':c['sha'],'camera':x['camera'],'finishMs':c.get('finish'),'mode':'stock only'});ims.append(im)
for yaw in [315,270]:
 sel=[(x,i)for x,i in zip(rows,ims)if x['yaw']==yaw]
 if not sel:continue
 M=Image.new('RGB',(4*370,2*330),'white');draw=ImageDraw.Draw(M)
 for j,(x,i)in enumerate(sel):
  t=Image.fromarray(i).convert('RGB');t.thumbnail((370,310));cx=(j%4)*370;cy=(j//4)*330;M.paste(t,(cx,cy+20));draw.text((cx+5,cy+3),f'Stock only {x["angle"]} deg / yaw {yaw}',fill='black')
 M.save(D/f'stock-contour0200-{yaw}-montage.jpg',quality=88)
(D/'rig-stock0200-receipt.json.gz').write_bytes(gzip.compress(raw,mtime=0))
q={'scope':'Actual sampled WebKit rigid transforms, preserved historical anchors; separate stock-only high-angle visual inspection, no fixed/slide high-angle claim or physical device/continuum acceptance.','run':52798127921,'artifact':int(sys.argv[2]),'zipSHA':expected,'anchors':checks,'newAngles':new,'oldRigSHA':H(oldpath.read_bytes()),'mergedRigSHA':H((D/'rig-merged0200.json').read_bytes()),'stockFrames':rows,'stockComplete':r.get('stockComplete',False)and len(rows)==14,'releaseReady':False}
(D/'rig-stock-proof0200.json').write_text(json.dumps(q,indent=2));print({'angles':new,'anchors':len(checks),'visualFrames':len(rows),'stockComplete':q['stockComplete']})
