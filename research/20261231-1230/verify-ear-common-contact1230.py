"""Compare complete source-separated mixed parent-pair sets before/after
exact common source ear re-triangulation at the same two fields. Child
counts naturally differ with tessellation. Require no new original
source-separated parent pairs and no lost ones; independent exact self
and shape checks remain separate. No clinical or release clearance."""
from pathlib import Path
import json,gzip
W=Path('../grid1230');P=Path('../grid1200');rows=[]
for mode in ['fixed','slide']:
 base=f'commoncoarsecover-{mode}-h12-p000-w5';ear='ear'+base
 a=json.load(open(W/'neighbor-summary-commoncoarsecover-w5-1230.json'));b=json.load(open(W/'neighbor-summary-earcommoncoarsecover-w5-1230.json'));aa=[x for x in a['rows']if x['mode']==mode];bb=[x for x in b['rows']if x['mode']==mode];assert len(aa)==len(bb)==16
 for q,r in zip(aa,bb):
  k=q['muscle'];assert k==r['muscle'] and q['stockPoseSHA']==r['stockPoseSHA'] and q['stockRestSHA']==r['stockRestSHA'] and q['stockFacesSHA']==r['stockFacesSHA'] and q['unresolved']==r['unresolved']==0
  def ids(label):return {(x['parent'],x['stockFace'])for x in json.load(gzip.open(W/f'{label}-{k}-ledger.json.gz'))['witnesses']}
  x,y=ids(base),ids(ear);assert len(x)==q['newSourceSeparatedParentPairs'] and len(y)==r['newSourceSeparatedParentPairs']
  rows.append({'mode':mode,'muscle':k,'originalParentPairs':len(x),'earParentPairs':len(y),'newEarParentPairs':len(y-x),'lostEarParentPairs':len(x-y),'originalChildPairs':q['newSourceSeparatedChildPairs'],'earChildPairs':r['newSourceSeparatedChildPairs']})
out={'scope':__doc__,'rows':rows,'allParentSetsIdentical':all(not(a['newEarParentPairs']or a['lostEarParentPairs'])for a in rows),'releaseReady':False};(W/'ear-common-contact-proof1230.json').write_text(json.dumps(out,indent=2));assert out['allParentSetsIdentical'];print('all 32 mixed parent contact sets identical')
