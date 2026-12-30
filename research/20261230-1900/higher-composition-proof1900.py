"""Research-only endpoint certificate. The few tetrahedra below tighter
singular reserve are exactly disjoint from correction supports. The composed
map is injective, and rank-one correction Jacobians per disjoint support
component bound the determinant. Not nonlinear motion, bone or release."""
from pathlib import Path
from fractions import Fraction as Q
import json,numpy as np,hashlib
D=Path('work1900advance');O=Path('work1900higher');r=lambda p:json.load(open(p));H=lambda b:hashlib.sha256(b).hexdigest()
rows=[]
for m,tag,tp in [('fixed','disjunctive','work1900hybrida/generic-tent-fixed-1_20.json'),('slide','minslack','work1900axis/patch-prism-slide-2_5.json')]:
 base=r(D/f'{tag}-field-{m}-0.84375-main-reserve-local1900.json');loc=r(D/f'{tag}-field-{m}-0.84375-local-reserve1900.json');fine=r(D/f'{tag}-reserve-tight-{m}-0.84375.json');t=r(tp)
 for q in [base,loc,fine]:
  assert all(v==0 for k,v in q['totals'].items()if k!='minSingularAtOrBelow0_60')
 assert loc['totals']['minSingularAtOrBelow0_60']==fine['totals']['minSingularAtOrBelow0_60']==0
 assert base['totals']['minSingularAtOrBelow0_55']==0
 assert t['tentInjectionSufficient'] and t['nonincidentIntersections']==0 and not t['projectionFailures']
 bad=[v for row in base['rows']for v in row['tightFailures']];assert len(bad)==base['totals']['minSingularAtOrBelow0_60'];den=int(base['coordinateCommonDenominator']);trace=[]
 for q in bad:
  lo=[Q(v,den)for v in q['mappedLoNumerator']];hi=[Q(v,den)for v in q['mappedHiNumerator']]
  for c in t['centers']:
   l=list(map(Q,c['supportLoExact']));u=list(map(Q,c['supportHiExact']));assert any(hi[k]<l[k] or u[k]<lo[k]for k in range(3))
  trace.append(q['vertices'])
 delta=np.load(O/f'vertex-delta-{m}.npz');ds={int(i):v for i,v in zip(delta['indices'],delta['deltaMm'])if np.any(v!=0)}
 for group in t['overlapComponents']:
  ids=group['centers'];ids=[i for g in ids for i in g]if isinstance(ids[0],list)else ids
  active={int(k)for i in ids for k in np.flatnonzero(ds[i])};assert len(active)==1,(m,ids,active)
 L=Q(t['globalCorrectionGradientExactUpper']);mn=min(Q(11,20),Q(3,5)*(1-L));mx=Q(17,10)*(1+L);dl=Q(3,5)*(1-L);du=Q(33,20)*(1+L);assert mn>Q(1,2) and mx<2 and dl>=Q(1,2) and du<=2
 rows.append({'mode':m,'allTightFailuresOutsideCorrectionSupport':True,'tightFailureTetrahedra':trace,'exactRankOnePerSupportComponent':True,'correctionLipschitzUpper':str(L),'composedSingularLower':str(mn),'composedSingularUpper':str(mx),'composedDetLower':str(dl),'composedDetUpper':str(du),'baseAndCorrectionInjective':True,'baseSHA':base['gridSHA'],'fineSHA':fine['fineDisplacementSHA'],'deltaSHA':H((O/f'vertex-delta-{m}.npz').read_bytes()),'releaseReady':False})
(O/'composition-proof1900.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2));print(rows)
