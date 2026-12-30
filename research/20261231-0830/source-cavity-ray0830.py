"""Independent exact dyadic axis-ray parity for each fully nested negative
source component. All source facets retained. An enclosed negative surface
is consistent with a cavity; does not establish anatomical purpose."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json
O=Path('work0830/results');P=O/'component-mesh'/'audit';r=json.load(open(O/'source-component-nesting0830.json'));assert r['complete']
out=[]
for z in r['rows']:
 for b in z['positiveComparisons']:
  if not b['nestedNoBoundaryContact']:continue
  k=z['muscle'];a=z['component'];c=b['positiveComponent'];V=np.fromfile(P/f'{k}-{c}.f32','<f4').reshape(-1,3);F=np.fromfile(P/f'{k}-{c}.u32','<u4').reshape(-1,3);X=np.fromfile(P/f'{k}-{a}.f32','<f4').reshape(-1,3);tri=V[F];lo=tri.min(1);hi=tri.max(1)
  rays=[]
  for j,p in enumerate(X[:min(len(X),6)]):
   p0=[Q.from_float(float(t))for t in p]
   for axis in range(3):
    ij=[(axis+1)%3,(axis+2)%3];m=np.all((lo[:,ij]<=p[ij])&(hi[:,ij]>=p[ij]),axis=1)&(hi[:,axis]>=p[axis]);ids=np.flatnonzero(m);hits=[];ambiguous=False;why=''
    for i in ids:
     t=[[Q.from_float(float(v))for v in x]for x in tri[i]];u=[t[1][j]-t[0][j]for j in ij];v=[t[2][j]-t[0][j]for j in ij];d=[p0[j]-t[0][j]for j in ij];det=u[0]*v[1]-u[1]*v[0]
     if det==0:ambiguous=True;why='parallel projected candidate';break
     s=(d[0]*v[1]-d[1]*v[0])/det;tt=(u[0]*d[1]-u[1]*d[0])/det
     if min(s,tt,1-s-tt)<0:continue
     h=t[0][axis]+s*(t[1][axis]-t[0][axis])+tt*(t[2][axis]-t[0][axis])-p0[axis]
     if h<0:continue
     if h==0 or min(s,tt,1-s-tt)==0:ambiguous=True;why='ray touches boundary/edge';break
     hits.append([int(i),str(h.numerator),str(h.denominator),1 if det>0 else -1])
    rays.append({'sourceVertex':j,'axis':axis,'broadCandidateCount':len(ids),'ambiguous':ambiguous,'why':why,'hitCount':len(hits),'winding':sum(x[3]for x in hits),'odd':bool(len(hits)%2),'hits':hits})
   if sum(not x['ambiguous']for x in rays)>=3:break
  usable=[q for q in rays if not q['ambiguous']];assert usable and all(q['odd'] and q['winding']==1 for q in usable),(k,a,usable)
  row={'muscle':k,'negativeComponent':a,'positiveComponent':c,'usableRays':len(usable),'rays':rays,'allInsideExactParity':True};out.append(row);print(k,a,'exact rays',len(usable),'winding',[q['winding']for q in usable],flush=True)
(O/'source-cavity-rays0830.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},separators=(',',':')))
