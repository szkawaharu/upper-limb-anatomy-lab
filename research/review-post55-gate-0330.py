"""Independently decode actual same-body 55-degree comparison and bounded
moving-draw gate reference PNGs. No clinical or physical-device claim."""
from pathlib import Path
from PIL import Image,ImageDraw,ImageChops
import json,hashlib,base64
W=Path('test-results/v077-post55-gate-review-0330');W.mkdir(parents=True,exist_ok=True)
H=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
def diff(a,b):
 a=Image.open(a).convert('RGBA');b=Image.open(b).convert('RGBA');assert a.size==b.size
 return sum(x!=y for x,y in zip(a.getdata(),b.getdata()))
post=Path('post55');gate=Path('gate');p=json.loads((post/'receipt.json').read_text());g=json.loads((gate/'receipt.json').read_text())
out={'scope':__doc__,'post55':{'artifact':18077257688,'expectedZIP_SHA':'2f3b2273fda42c4270bf7cca723f764873ade3a793d2fabdee13925b604df588','receiptSHA':H(post/'receipt.json'),'uploads':p['deltoidUploads'],'frames':[]},'gate':{'artifact':18076656932,'expectedZIP_SHA':'dd301d9a03cd61c5b7948968e7c9cfcbcf962421937d09e82a0b3dbd4127e51d','receiptSHA':H(gate/'receipt.json'),'rows':[]},'releaseReady':False}
assert p['complete'] and g['complete'] and g['allPassed']
sheet=Image.new('RGB',(990,930),(18,24,34));d=ImageDraw.Draw(sheet)
for i,v in enumerate(['posterior-close','lateral','oblique315']):
 a=post/(v+'-shared-ordinary.png');b=post/(v+'-patch-ordinary.png');c=post/(v+'-shared-return-ordinary.png')
 h=diff(post/(v+'-shared-highlight.png'),post/(v+'-patch-highlight.png'));x=diff(a,b);y=diff(a,c);assert not x and not y and not h
 out['post55']['frames'].append({'view':v,'ordinaryChangedPixels':x,'highlightChangedPixels':h,'returnChangedPixels':y,'sourceSHA':H(a),'patchSHA':H(b)})
 im=Image.open(a).convert('RGB');im.thumbnail((320,410));sheet.paste(im,(i*330+(320-im.width)//2,35));d.text((i*330+6,6),v+' shared = patched',fill='white')
for r in g['rows']:
 n=r['trial'];a=gate/f'trial-{n}-exact.png';v=diff(a,gate/'trial-0-exact.png');assert v==0
 out['gate']['rows'].append({'trial':n,'mode':r['mode'],'inputWallMs':r['inputWall'],'fenceCompletedWallMs':r['visibleWall'],'firstHighGpuAfterUpMs':r['firstHighAfterUpMs'],'queuePeak':r['gate']['queuePeak'],'draws':len(r['gate']['rows']),'skips':r['gate']['skips'],'pollMax':r['gate']['pollMax'],'maxSubmit':max(x['submitMs']for x in r['gate']['rows']),'referenceDiffPixels':v,'imageSHA':H(a)})
im=Image.open(gate/'trial-0-exact.png').convert('RGB');im.thumbnail((450,460));sheet.paste(im,(260,440));d.text((5,450),'Touch endpoint (artificial close camera): same exact reference pixels in all four runs',fill='white')
out['complete']=True;(W/'receipt.json').write_text(json.dumps(out,indent=2));sheet.save(W/'review.jpg',quality=83)
print('INDEPENDENT0330',json.dumps(out),flush=True)
s=base64.b64encode((W/'review.jpg').read_bytes()).decode()
for i in range(0,len(s),3000):print('REVIEW0330',i//3000,s[i:i+3000],flush=True)
