"""Independent trusted cancellation/state receipt checks. Browser-equivalent
orientation sequence only; not physical iPhone/iPad, no pixel assertions."""
import json,gzip
from pathlib import Path
R=Path('research/20261231-2230');rows=[]
for dev in ['phone','ipad']:
 d=json.load(gzip.open(R/f'orientation-{dev}-receipt2230.json.gz'))
 assert d['complete'] and not d['errors'] and len(d['rows'])==2
 for r in d['rows']:
  a,b,c=r['before'],r['after'],r['next'];assert r['pass']
  assert a['pointers']==1 and (a['hold'] is not None if r['mode']=='pending' else a['direct']['field']=='elev')
  assert b['pointers']==0 and not b['hold'] and not b['direct'] and not b['pending'] and not b['moving'] and b['actual']==b['requested']==a['actual']
  assert b['other']==a['other'] and b['visible']==17 and not b['glError'] and not b['auto'] and not b['protect']
  assert any(e['type']=='pointercancel' and e['trust'] and e['pointer']=='touch' for e in b['events'])
  f,e=c['fresh'],c['end'];assert e['actual']>f['actual'] and e['actual']==e['requested'] and not e['pointers'] and not e['direct'] and not e['hold'] and not e['glError'] and f['other']==e['other']
  assert any(q['type']=='pointerup'and q['trust']and q['pointer']=='touch' for q in e['events'])
  rows.append(dict(device=dev,profile=r['profile'],mode=r['mode'],cancelBefore=a['actual'],cancelAfter=b['actual'],nextStart=f['actual'],nextEnd=e['actual'],trustedCancel=True,cleanState=True,inactiveExact=True))
p=R/'orientation-proof2230.json';p.write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2));print(rows)
