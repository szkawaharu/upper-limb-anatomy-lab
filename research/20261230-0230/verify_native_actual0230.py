from pathlib import Path
import json,hashlib,sys,statistics
import numpy as np
from PIL import Image,ImageDraw
r=Path(__file__).parent;browser=sys.argv[1];p=r/f'{browser}-vis';rep=json.load(open(p/'receipt.json'));H=lambda b:hashlib.sha256(b).hexdigest()
refs={x['angle']:x['sha']for x in json.load(open(r/'field-reference-hashes0200.json'))}
rows=[];checks=[];ts=[]
def check(name,d):
 im=Image.open(p/(name+'.png')).convert('RGBA');got=H(np.asarray(im)[::-1].tobytes());assert got==d['capture']['sha'],(name,got,d['capture']['sha']);checks.append(dict(file=name+'.png',sha=got))
def info(i,x):
 a=x['fullPose']['elev'];g=x['gpu'];assert g['position']==refs[a]==g['typedPosition'];assert g['normal']==g['typedNormal']and g['index']==g['typedIndex'];assert x['capture']['err']==0;assert len(x['visible'])==17
 t=[q['ms']for q in x['draws']if q['mode']=='native'];ts.extend(t)
 return dict(angle=a,position=g['position'],normal=g['normal'],index=g['index'],rgba=x['capture']['sha'],calls=x['calls'],drawMs=t,captureJs=x['capture']['js'],captureFinish=x['capture']['finish'])
for i,x in enumerate(rep['frames']):
 a=x['fullPose']['elev'];check(f'native-{i}-{a:g}',x);rows.append(info(i,x))
for x in rep['compare']:
 a=x['fullPose']['elev'];check(f'reference-{a:g}',x);assert x['reference']=={k:x['gpu'][k]for k in ['position','normal','index']}
for x in rep.get('guards',[]):
 a=x['r']['fullPose']['elev'];plane=x['r']['fullPose']['plane'];check(f'guard-{a:g}-{plane:g}',x['r']);check(f'stock-{a:g}-{plane:g}',x['s']);assert x['r']['capture']['sha']==x['s']['capture']['sha'];assert not x['r']['runtimeReady']
if 'return87' in rep:check('return87',rep['return87']);assert rep['return87']['capture']['sha']==rep['frames'][0]['capture']['sha']
assert len(rows)==13 and all(rows[i]['rgba']==rows[12-i]['rgba']for i in range(6));assert rep['complete']
out=dict(scope=rep['scope'],browser=browser,backend=rep['runtime']['backend'],frames=rows,checks=checks,rawRGBAAllVerified=True,reverseSixExact=True,staticCompareExact=len(rep['compare']),guardExact=len(rep['guards']),version=rep['runtime'],captureJSRange=[min(x['captureJs']for x in rows),max(x['captureJs']for x in rows)],captureEndRange=[min(x['captureFinish']for x in rows),max(x['captureFinish']for x in rows)],fieldUpdateRange=[min(ts),max(ts)],releaseReady=False)
(r/f'native-actual-{browser}-proof0230.json').write_text(json.dumps(out,indent=2))
# 4 stills from same real display. Not evidence of clinical validity.
names=['native-0-87','native-2-88','native-4-89','native-6-90'];w=480;h=425
mo=Image.new('RGB',(w*2,h*2),(255,255,255));draw=ImageDraw.Draw(mo)
for i,name in enumerate(names):
 im=Image.open(p/(name+'.png')).convert('RGB');im.thumbnail((w,h-24));x=(i%2)*w;y=(i//2)*h;mo.paste(im,(x+(w-im.width)//2,y+24));draw.text((x+12,y+5),f'{browser}: {name.split("-")[-1]} degrees (research)',fill=(0,0,0))
mo.save(r/f'native-actual-{browser}-montage0230.jpg',quality=92)
print(json.dumps({k:v for k,v in out.items()if k not in ['frames','checks']},ensure_ascii=False,indent=2))
