"""Independent screenshot and actual drawScene submission-timing review.
Chromium software GPU on phone/tablet viewports, not physical Safari.
The renderer's drawScene timestamp is submission, not scanout or GPU completion."""
from pathlib import Path
from PIL import Image,ImageDraw
import json,hashlib,base64,math
P=Path('prior-touch');W=Path('test-results/v077-touch-frames-review-0330');W.mkdir(parents=True,exist_ok=True)
j=json.loads((P/'receipt.json').read_text());H=lambda f:hashlib.sha256(f.read_bytes()).hexdigest()
assert H(P/'receipt.json') # receipt hash preserved in output
out={'scope':__doc__,'sourceArtifactId':18075244457,'sourceZIPExpectedSHA':'e571cfabc2beec249d4c75a9dad3a43114eb063478d49312a0b95422c458fa65','receiptSHA':H(P/'receipt.json'),'sourceComplete':j['complete'],'sourceAllPassed':j['allPassed'],'rows':[],'releaseReady':False}
sheet=Image.new('RGB',(960,1160),(15,22,35));d=ImageDraw.Draw(sheet)
for i,row in enumerate(j['rows']):
 assert row['pass'] and row['allTrusted']
 f=P/(row['profile'].replace(' ','-')+'-'+str(row['stroke'])+'-'+str(row['direction'])+'.png')
 image=Image.open(f).convert('RGB');image.thumbnail((310,535));x=i%3*320;y=i//3*580;sheet.paste(image,(x+(310-image.width)//2,y+36));d.text((x+6,y+4),f"{row['profile']} | {row['stroke']}px | end {row['target']}",fill='white')
 events=row['end']['log'];down=next(x for x in events if x['event']=='pointerdown');up=next(x for x in events if x['event']=='pointerup');frames=row['observed']['rows'];assert frames
 target=row['target'];ends=[f for f in frames if f['angle']==target];assert ends
 high=[f for f in ends if not f['moving']]
 gaps=[b['at']-a['at']for a,b in zip(frames,frames[1:])]
 out['rows'].append({'profile':row['profile'],'stroke':row['stroke'],'direction':row['direction'],'target':target,'inputWallMs':row['inputWall'],'screenshotWallMs':row['screenshotWall'],'totalWallMs':row['wallMs'],'pointerInputSpanMs':up['at']-down['at'],'firstTargetDrawRelativeToUpMs':ends[0]['at']-up['at'],'firstTargetHighDrawRelativeToUpMs':None if not high else high[0]['at']-up['at'],'lastObservedFrameRelativeToUpMs':frames[-1]['at']-up['at'],'distinctDrawAngles':len(set(f['angle']for f in frames)),'drawCount':len(frames),'maxDrawGapMs':max(gaps or [0]),'maxDrawJsMs':max(f['jsMs']for f in frames),'drawAngles':[[f['angle'],f['moving'],round(f['at']-down['at'],2)]for f in frames],'imageSHA':H(f),'imageSize':list(Image.open(f).size)})
out['complete']=len(out['rows'])==6 and out['sourceComplete']and out['sourceAllPassed'];assert out['complete'];(W/'summary.json').write_text(json.dumps(out,indent=2))
sheet.save(W/'touch-final-montage.jpg',quality=83)
print('TOUCH_FRAME_SUMMARY',json.dumps(out),flush=True)
b=base64.b64encode((W/'touch-final-montage.jpg').read_bytes()).decode()
for i in range(0,len(b),3000):print('TOUCH_MONTAGE',i//3000,b[i:i+3000],flush=True)
