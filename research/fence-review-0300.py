from pathlib import Path
from PIL import Image
import numpy as np,json,hashlib,sys
W=Path('recovery1229-0300');name=sys.argv[1];p=W/name;H=lambda f:hashlib.sha256(f.read_bytes()).hexdigest();j=json.loads((p/'receipt.json').read_text());typ='interrupt' if 'interrupt' in name else 'full'
def pixels(a,b):
 A=np.array(Image.open(p/a).convert('RGBA'));B=np.array(Image.open(p/b).convert('RGBA'));assert A.shape==B.shape;return int((A!=B).any(2).sum())
rows=[];static=[]
if typ=='interrupt':
 for r in j['rows']:
  phase=r['phase'];f=r['initial']['frame'];d={v:pixels(f'{phase}-final-{v}.png',f'{phase}-reference-{v}.png')for v in ['low','high']}
  assert not any(d.values())
  rows.append(dict(phase=phase,cap=r['cap'],pressWall=r['pressWall'],finishWall=r['finishWall'],sameLow=r['sameLow'],sameHigh=r['sameHigh'],stale=len(r['stale']),seed50=len(r['seed50']),aborted=r['initial']['aborted'],inFlight=r['activeStage'].get('inFlight'),stageCount=len(f['times']),maxSubmit=max([x.get('submitMs',0)for x in f['times']]or[0]),maxPoll=max([x.get('pollMaxMs',0)for x in f['times']]or[0]),maxHeartbeat=max(f['heart']or[0]),pixelDiff=d))
else:
 refs={}
 for r in j['rows']:
  key=json.dumps([r['high']['pose'],r['high']['camera']]);refs.setdefault(key,len(refs));i=refs[key];phase=r['phase'];n=r['id']
  d={v:pixels(f'{phase}-{n}-{v}.png',f'ref-{i}-{v}.png')for v in ['low','high']};assert not any(d.values())
  rows.append(dict(phase=phase,cap=r['cap'],angle=r['angle'],lowWall=r['lowWall'],highWall=r['highWall'],hit=r['hit'],pixelDiff=d))
 for r in j['static']:
  phase=r['phase'];x=r['initial'];f=x['frame'];d=pixels(f'{phase}-initial-high-reference.png',f'{j["static"][0]["phase"]}-initial-high-reference.png');assert d==0
  static.append(dict(phase=phase,cap=r['cap'],elapsed=x['ended']-x['started'],stages=len(f['times']),maxStage=f['maxStage'],maxSubmit=max([q.get('submitMs',0)for q in f['times']]or[0]),maxPoll=max([q.get('pollMaxMs',0)for q in f['times']]or[0]),polls=sum(q.get('polls',0)for q in f['times']),maxHeartbeat=max(f['heart']or[0]),pixelDiff=d))
out={'scope':'Independent decoded pixel equality and actual operation receipt metrics; no physical-device claim.','zipSHA':H(W/(name+'.zip')),'receiptSHA':H(p/'receipt.json'),'type':typ,'complete':j['complete'],'rows':rows,'static':static,'interruptSafe':j.get('interruptSafe'),'stageSeedHit':j.get('stageSeedHit'),'releaseReady':False}
(W/(name+'-review.json')).write_text(json.dumps(out,indent=2))
print(json.dumps(out,indent=2))
