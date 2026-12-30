from pathlib import Path
import json
D=Path('work1930interp');rows=[]
for a,b in [(.84375,.859375),(.859375,.875)]:
 for m in ['fixed','slide']:
  p=D/f'linear-{m}-{a:g}-{b:g}';r=json.load(open(p/'receipt.json'));d=json.load(open(p/'dimension.json'));assert r['all16'] and not r['sourceSeparatedUnresolved'] and not r['exactNewDyadicWitnessPairs'] and not d['unresolved']
  x={'mode':m,'interval':[a,b],'sweptAabbPairs':sum(v['swept']['sweptAabbPairs']for v in r['rows']),'fixedAxisCertified':sum(v['swept']['sweptAabbPairs']-v['swept']['unresolved']for v in r['rows']),'sourceSeparatedSubdivCertified':sum(v['subdivision']['subdivCertified']for v in r['rows']),'sourceSegmentNonparallelCertified':d['sourceSegmentPairs'],'newSeparatedUnresolved':r['sourceSeparatedUnresolved'],'increasedContactDimensionUnresolved':d['unresolved']};assert x['sweptAabbPairs']==sum(x[k]for k in ['fixedAxisCertified','sourceSeparatedSubdivCertified','sourceSegmentNonparallelCertified']);rows.append(x)
keys=[k for k in rows[0]if k not in ('mode','interval')]
out={'scope':'Stored linearly interpolated decoded surfaces and actual sampled stock endpoint arrays. 16 stock muscles: no new source separated contact and no area dimension increase of source segment contacts. Not actual nonlinear motion or continuous bone penetration.','rows':rows,'totals':{k:sum(r[k]for r in rows)for k in keys},'releaseReady':False};(D/'linear-contact-bridge1930.json').write_text(json.dumps(out,indent=2));print(out)
