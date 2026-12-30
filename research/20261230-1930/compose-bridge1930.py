"""Stored-linear ambient composition certificate using exact local support
tetrahedron boxes. For either endpoint, if correction may apply, both
endpoint base Jacobians are bounded close to identity on that source
tetrahedron. Thus J of blended compositions obeys ||J-I||_F<=L.
SVD trace inequality gives sum (sigma_i-1)^2<=L^2. Positive determinant
follows from ||J-I||<1. Product lower >=1-sum(max(0,1-sigma_i))
>=1-sqrt(3)L; upper by AM-GM <=(1+L/sqrt(3))^3. Rational 7/4 and
3/5 enclose sqrt(3) and 1/sqrt(3). Outside support union the exact
base interpolation Bernstein certificate applies. Not actual nonlinear
rig, continuous bone contact, clinical or device acceptance."""
from pathlib import Path
from fractions import Fraction as Q
import json,math
D=Path('work1930interp');rows=[]
def ceil_sqrt(x):
 q=Q(math.ceil(math.sqrt(float(x))*1000000)+1,1000000);assert q*q>=x;return q
for a,b in [(.84375,.859375),(.859375,.875)]:
 for m in ['fixed','slide']:
  r=[json.load(open(D/f'interp-{m}-{k}-{a:g}-{b:g}.json'))for k in ['main','local','fine']]
  assert all(not any(x['totals'].values())for x in r)
  assert all(x['correctionGradientUpper']==r[0]['correctionGradientUpper']for x in r)
  G=ceil_sqrt(max(Q(t['exactGlobalGradientSquared'])for x in r for t in x['rows']))
  d=ceil_sqrt(max(Q(t['exactLocalGradientSquared'])for x in r for t in x['rows']))
  c=max(map(Q,r[0]['correctionGradientUpper']))
  L=d+c*(1+d)
  lo=min(Q(13,20),1-Q(7,4)*L);hi=max(Q(7,5),(1+Q(3,5)*L)**3)
  s0=min(Q(14,25),1-L);s1=max(Q(31,20),1+L);J=max(G,L)
  assert lo>=Q(1,2) and hi<=2 and s0>=Q(1,2) and s1<=2 and J<1
  rows.append({'mode':m,'interval':[a,b],'baseLinearCertificateCount':3,'baseTetraIntervals':sum(t['tetrahedra']for x in r for t in x['rows']),'possibleCorrectionSupportTetraIntervals':sum(t['possibleCorrectionSupportTets']for x in r for t in x['rows']),'localBaseFrobeniusUpper':str(d),'globalBaseFrobeniusUpper':str(G),'correctionFrobeniusUpper':str(c),'composedLocalFrobeniusUpper':str(L),'composedDetLower':str(lo),'composedDetUpper':str(hi),'composedSingularLower':str(s0),'composedSingularUpper':str(s1),'ambientDisplacementLipschitzUpper':str(J),'releaseReady':False})
o={'scope':__doc__,'rows':rows,'allPassed':True,'releaseReady':False};(D/'material-composed-bridge1930.json').write_text(json.dumps(o,indent=2));print(o)
