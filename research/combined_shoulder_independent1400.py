"""Independent readback of combined shoulder controls actual screenshots and
trusted pointer receipts. No physical device or geometry acceptance."""
from pathlib import Path as P
import json,hashlib,base64,io
import numpy as np
from PIL import Image,ImageDraw
D=next(x.parent for x in P('/tmp/combined1400').rglob('receipt.json'));r=json.load(open(D/'receipt.json'));assert r['complete']and r['allChecks']and len(r['rows'])==4
H=lambda b:hashlib.sha256(b).hexdigest()
out=P('test-results/v077-combined-shoulder-independent1400');out.mkdir(parents=True,exist_ok=True)
sheet=Image.new('RGB',(4*360,2*450),'white');draw=ImageDraw.Draw(sheet);rows=[]
for i,x in enumerate(r['rows']):
 profile=x['profile'];o=x['optIn'];tag=profile.replace(' ','-')+'-1-'+('on'if o else'off');g0=x['gestures'][0];g1=x['gestures'][1]
 assert all(g['reachable']and all(g['checks'].values()) for g in x['gestures'])
 assert [g0['before']['actual'],g0['after']['actual'],g1['after']['actual']]==[0,87,171]
 checked=0
 for k,g in enumerate(x['gestures']):
  f=D/(tag+'-'+str(k)+'.png');im=Image.open(f).convert('RGBA');a=np.asarray(im,dtype=np.uint8);raw=np.ascontiguousarray(a[::-1]);assert H(raw.tobytes())==g['png']['sha'];checked+=1
  assert len(g['png']['visible'])==17 and g['png']['err']==0
  assert any(z['event']=='pointerup'and z['trusted']and z['type']=='touch'for z in g['trace']['events'])
 cr=x['cancelAndReturn'];assert cr['ret']['meta']['pose']['elev']==47 and cr['ret']['meta']['pose']['plane']==53
 assert any(z['event']=='pointercancel'and z['trusted']and z['type']=='touch' for z in cr['cancelled']['trace']['events'])
 files=[]
 if o:
  f=D/(tag+'-protected-page.png');assert H(f.read_bytes())==x['protected']['pagePngSha']
  assert not x['protected']['tip']['outside']and not x['protected']['status'];files=[f,f];checked+=1
 else:
  a=D/(tag+'-clipped-page.png');b=D/(tag+'-fitted-page.png');assert H(a.read_bytes())==x['clipped']['pagePngSha']and H(b.read_bytes())==x['fitted']['pagePngSha']
  assert x['clipped']['status']and not x['clipped']['toastVisible']and not x['fitted']['clip']['status']and not x['fitted']['clip']['tip']['outside'];assert x['fitted']['meta']['actual']==171 and not x['fitted']['meta']['auto']and not x['fitted']['meta']['protect'];files=[a,b];checked+=2
 for j,f in enumerate(files):
  im=Image.open(f).convert('RGB');im.thumbnail((350,410));xx=i*360;yy=j*450;sheet.paste(im,(xx+(360-im.width)//2,yy+28));draw.text((xx+5,yy+5),profile+' '+('ON'if o else 'OFF')+' '+('after'if j else 'before'),fill='black')
 rows.append({'profile':profile,'optIn':o,'poseSequence':[0,87,171],'gestureAndPageImagesVerified':checked,'cancelled':cr['cancelled']['m']['actual'],'returned':cr['ret']['meta']['pose']['elev'],'tipPositionAtSecondRelease':g1['after']['tip'],'checks':True})
print('COMBINED_INDEPENDENT',json.dumps(rows),flush=True)
sheet.save(out/'review.jpg',quality=90);(out/'receipt.json').write_text(json.dumps({'rows':rows,'sourceReceiptSha':H((D/'receipt.json').read_bytes()),'releaseReady':False},indent=2))
im=sheet.copy();im.thumbnail((1250,780));buf=io.BytesIO();im.save(buf,format='JPEG',quality=82);raw=buf.getvalue();print('COMBINED_THUMB_SHA',H(raw));b=base64.b64encode(raw).decode()
for i in range(0,len(b),4096):print('COMBINED_THUMB_CHUNK',i//4096,b[i:i+4096])
