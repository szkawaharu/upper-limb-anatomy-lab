"""Independent readback of combined shoulder controls actual screenshots and
trusted pointer receipts. No physical device or geometry acceptance."""
from pathlib import Path as P
import json,hashlib,base64,io
import numpy as np
from PIL import Image,ImageDraw
D=next(x.parent for x in P('/tmp/webkit1430').rglob('receipt.json'));r=json.load(open(D/'receipt.json'));assert r['complete']and r['allChecks']and len(r['rows'])==4
H=lambda b:hashlib.sha256(b).hexdigest()
out=P('test-results/v077-combined-webkit-independent1430');out.mkdir(parents=True,exist_ok=True)
sheet=Image.new('RGB',(4*360,2*450),'white');draw=ImageDraw.Draw(sheet);rows=[]
for i,x in enumerate(r['rows']):
 profile=x['profile'];o=x['optIn'];tag=profile.replace(' ','-')+'-1-'+('on'if o else'off');g0=x['gestures'][0];g1=x['gestures'][1]
 assert all(g['reachable']and all(g['checks'].values()) for g in x['gestures'])
 assert [g0['before']['actual'],g0['after']['actual'],g1['after']['actual']]==[0,87,171]
 checked=0
 for k,g in enumerate(x['gestures']):
  f=D/(tag+'-'+str(k)+'.png');im=Image.open(f).convert('RGBA');a=np.asarray(im,dtype=np.uint8);raw=np.ascontiguousarray(a[::-1]);assert H(raw.tobytes())==g['png']['sha'];checked+=1
  assert len(g['png']['visible'])==17 and g['png']['err']==0
  assert any(z['event']=='pointerup'and z['trusted']and z['type']=='mouse'for z in g['trace']['events'])
 cr=x['returnStroke'];assert cr['meta']['pose']['elev']==47 and cr['meta']['pose']['plane']==53
 assert any(z['event']=='pointerup'and z['trusted']and z['type']=='mouse' for z in cr['trace']['events'])
 files=[]
 if o:
  f=D/(tag+'-protected-page.png');assert H(f.read_bytes())==x['protected']['pagePngSha']
  assert not x['protected']['tip']['outside']and not x['protected']['status'];files=[f,f];checked+=1
 else:
  a=D/(tag+'-clipped-page.png');b=D/(tag+'-fitted-page.png');assert H(a.read_bytes())==x['clipped']['pagePngSha']and H(b.read_bytes())==x['fitted']['pagePngSha']
  assert x['clipped']['status']and not x['clipped']['toastVisible']and not x['fitted']['clip']['status']and not x['fitted']['clip']['tip']['outside'];assert x['fitted']['meta']['actual']==171 and not x['fitted']['meta']['auto']and not x['fitted']['meta']['protect'];files=[a,b];checked+=2
 for j,f in enumerate(files):
  im=Image.open(f).convert('RGB');im.thumbnail((350,410));xx=i*360;yy=j*450;sheet.paste(im,(xx+(360-im.width)//2,yy+28));draw.text((xx+5,yy+5),profile+' '+('ON'if o else 'OFF')+' '+('after'if j else 'before'),fill='black')
 rows.append({'profile':profile,'optIn':o,'poseSequence':[0,87,171],'gestureAndPageImagesVerified':checked,'returned':cr['meta']['pose']['elev'],'tipPositionAtSecondRelease':g1['after']['tip'],'checks':True})
C=next(x.parent for x in P('/tmp/chromium1400').rglob('receipt.json'));c=json.load(open(C/'receipt.json'));assert c['complete']and c['allChecks']
comparisons=[]
for a,b in zip(r['rows'],c['rows']):
 assert a['profile']==b['profile']and a['optIn']==b['optIn']
 for g,h in zip(a['gestures'],b['gestures']):
  assert g['after']['pose']==h['after']['pose']and g['after']['actual']==h['after']['actual']and g['after']['protect']==h['after']['protect']
  p=np.array([g['after']['tip']['px'],g['after']['tip']['py']]);q=np.array([h['after']['tip']['px'],h['after']['tip']['py']])
  comparisons.append({'profile':a['profile'],'optIn':a['optIn'],'angle':g['after']['actual'],'exactPose':True,'tipDifferenceCssPx':float(np.linalg.norm(p-q)),'sameOutside':g['after']['tip']['outside']==h['after']['tip']['outside']})
assert max(x['tipDifferenceCssPx']for x in comparisons)<1e-9 and all(x['sameOutside']for x in comparisons)
print('WEBKIT_INDEPENDENT',json.dumps({'rows':rows,'crossEngine':comparisons}),flush=True)
sheet.save(out/'review.jpg',quality=90);(out/'receipt.json').write_text(json.dumps({'rows':rows,'crossEngine':comparisons,'sourceReceiptSha':H((D/'receipt.json').read_bytes()),'releaseReady':False},indent=2))
im=sheet.copy();im.thumbnail((1250,780));buf=io.BytesIO();im.save(buf,format='JPEG',quality=82);raw=buf.getvalue();print('WEBKIT_THUMB_SHA',H(raw));b=base64.b64encode(raw).decode()
for i in range(0,len(b),4096):print('WEBKIT_THUMB_CHUNK',i//4096,b[i:i+4096])
