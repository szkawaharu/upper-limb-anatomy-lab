from pathlib import Path
import json,hashlib
D=Path('work1930bridge859');P=D/'prism-pose-0.859375';r=lambda p:json.load(open(p));H=lambda b:hashlib.sha256(b).hexdigest()
rows=[]
certificate=r(D/'composition-proof1930.json')
for m in ['fixed','slide']:
 q=r(P/f'{m}-split.json');ind=r(D/'independent-pose-0.859375'/f'{m}-split.json')
 keys=['gridSHA','sourceSHA','facesSHA','highSHA','lowSHA','decodedSHA','evalSHA']
 assert all(q[k]==ind[k] for k in keys),(m,[k for k in keys if q[k]!=ind[k]])
 assert ind['originalOwnerHighExact'] and ind['exactDecodedBinary64'] and q['decodedSHA']==H((P/f'{m}-decoded.bin').read_bytes())
 c=r(D/f'prism-{m}-contact.json');n=r(D/f'prism-{m}-neighbors.json');b=r(P/f'{m}-decoded-bone1200.json');i=r(D/f'ideal-{m}.json');met=next(v for v in r(P/'compact-common-metrics1200.json')['rows']if v['mode']==m)
 assert q['decodedSHA']==c['positionSHA']==n['positionSHA']==b['candidateSHA']==met['positionSHA']
 assert len(b['rows'])==82 and b['sourceParentCoverage']==c['sourceParentCoverage']==227978
 assert c['nonshared']['newSeparatedParentPairs']==c['nonshared']['unresolved']==c['shared']['newExtra']==c['shared']['unresolved']==0
 assert c['nonshared']['newOrIncreasedChildWitnesses']==i['witnesses']==4521 and not i['notPoint']
 assert n['summary']=={'muscles':16,'newSourceSeparatedParentPairs':0,'unresolved':0,'newOrIncreasedChildWitnesses':0}
 assert b['summary']['restRelative']['violating']==b['summary']['restRelative']['unresolved']==0
 assert not any(met[k]for k in ['poseRoundedDegenerateChildren','edgeViolations','areaViolations','directionViolations'])
 p=next(x for x in certificate['rows']if x['mode']==m);assert p['baseAndCorrectionInjective'] and p['deltaSHA']==H((D/f'vertex-delta-{m}.npz').read_bytes())
 rows.append({'mode':m,'angle':.859375,'geometrySHA':q['decodedSHA'],'ownerCount':ind['trueOwnerCount'],'independentHashIdentity':True,'materialCompositionPass':True,'sourceParentCoverage':227978,'nativeNewParentPairs':0,'nativeNewSharedExtra':0,'nativeUnresolved':0,'idealPointWitnesses':4521,'nativeEncodingExtensionMaxMm':i['actualEncodingMaxLengthMm'],'all16StockPass':True,'all82BoneSamplePass':True,'shapeMetricViolations':0,'releaseReady':False})
out={'scope':'Actual .859375 rig sampled endpoint research only: exact native and adjacent muscle contacts, independent exact geometry and owner IDs, bone depth comparison, material map. Not actual rendering or continuous/a real-device qualification.','rows':rows,'allPassedNumericalSample':True,'releaseReady':False}
(D/'endpoint-proof1930.json').write_text(json.dumps(out,indent=2));print(out)
