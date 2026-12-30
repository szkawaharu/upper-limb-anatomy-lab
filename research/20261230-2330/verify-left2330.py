from pathlib import Path
import json,hashlib,gzip
import numpy as np
from PIL import Image,ImageDraw
D=Path('work2330ui');A=D/'artifact';H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(A/'receipt.json'));m=json.load(open(A/'candidate-manifest.json'));assert r['complete']and r['allChecks']and not r['errors']and not r['releaseReady']and len(r['rows'])==4;assert H((A/'index-candidate.html').read_bytes())==m['candidateIndexSha256']and H((A/'joint-drag-v077-edge.js').read_bytes())==m['candidateEngineSha256'];rows=[];ims=[];pagelist=[]
for x in r['rows']:
 tag=x['profile'].replace(' ','-')+'-1-'+('on'if x['optIn']else'off');assert x['base']['side']=='left'and not x['base']['auto']and not x['base']['protect']and len(x['gestures'])==2 and x['noopStatusMutations']==0
 for g in x['gestures']:
  p=g['png'];f=A/f'{tag}-{g["trial"]}.png';im=np.asarray(Image.open(f).convert('RGBA'));assert im.shape==(p['h'],p['w'],4)and H(im[::-1].tobytes())==p['sha']and p['err']==0 and len(p['visible'])==17
  assert all(g['checks'].values())and g['before']['other']==g['after']['other'] and all(g['before']['pose'][k]==g['after']['pose'][k]for k in g['before']['pose']if k not in ['elev','plane']) and g['after']['actual']==g['p']['prediction'][0]and g['after']['pose']['plane']==g['p']['prediction'][1]and g['press']['pressed']=={'field':'elev','side':'left'}
  events=g['trace']['events'];assert any(z['event']=='pointerup'and z['trusted']and z['type']=='touch'for z in events);moves=sum(z['event']=='pointermove'and z['trusted']and z['type']=='touch'for z in events);assert moves>=1;rows.append({'profile':x['profile'],'optIn':x['optIn'],'trial':g['trial'],'angle':[g['before']['actual'],g['after']['actual']],'plane':g['after']['pose']['plane'],'trustedMoveCount':moves,'rgbaSHA':p['sha'],'otherArmExact':True,'nonShoulderExact':True,'offscreen':g['after']['tip']['outside'],'protected':g['after']['protect']});ims.append((tag+f'-{g["trial"]}',Image.open(f).convert('RGB')))
 for k in ['clipped','fitted','protected']:
  if k not in x:continue
  f=A/f'{tag}-{k}-page.png';assert H(f.read_bytes())==x[k]['pagePngSha'];pagelist.append((tag+' '+k,Image.open(f).convert('RGB')))
 q=x['cancelAndReturn'];assert not q['cancelled']['pressed']['field'] and any(z['event']=='pointercancel'and z['trusted']for z in q['cancelled']['trace']['events']) and q['ret']['meta']['pose']['elev']==47 and q['ret']['meta']['pose']['plane']==53
assert len(rows)==8 and len(pagelist)==6
M=Image.new('RGB',(4*360,2*350),'white');d=ImageDraw.Draw(M)
for i,(n,im)in enumerate(ims):im.thumbnail((360,330));x=(i%4)*360;y=(i//4)*350;M.paste(im,(x,y+20));d.text((x+5,y+3),n,fill='black')
M.save(D/'left-shoulder-montage2330.jpg',quality=86)
o={'scope':'Actual trusted Chromium touch emulation for left shoulder candidate; same candidate SHA as prior, not physical Safari/device or production release.','run':52770919812,'artifact':18250151433,'zipSHA':H((D/'shoulder-left.zip').read_bytes()),'candidate':m,'rows':rows,'rawCanvasVerified':len(ims),'pagePNGVerified':len(pagelist),'cancelReturnVerified':4,'otherArmAndNonShoulderExact':True,'allPassed':True,'releaseReady':False};(D/'left-shoulder-proof2330.json').write_text(json.dumps(o,indent=2));(D/'left-shoulder-receipt2330.json.gz').write_bytes(gzip.compress((A/'receipt.json').read_bytes(),mtime=0));print([(z['profile'],z['optIn'],z['angle'],z['trustedMoveCount'])for z in rows])
