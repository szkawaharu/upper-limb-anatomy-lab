"""Independent exact squared intersection-segment length comparison for
same-topology pair identities, before/after. Length of triangle intersection
is a contact geometry diagnostic, not penetration depth or clinical measure."""
from pathlib import Path
import numpy as np,sys,json,math,importlib.util
from fractions import Fraction as Q
from functools import lru_cache
D=Path('work0300');kind=sys.argv[1];a=float(sys.argv[2]);tag=sys.argv[3]
sp=importlib.util.spec_from_file_location('audit',D/('rhomb-audit0300.py' if kind=='rhomb' else 'trap-audit-coupled0300.py'));au=importlib.util.module_from_spec(sp);sp.loader.exec_module(au)
base=json.load(open(D/f'{kind}-audit-base-{a:g}/receipt.json'));cand=json.load(open(D/f'{kind}-audit-{tag}-{a:g}/receipt.json'));V0=au.get(a,'base');V1=au.get(a,tag);F=au.F
assert base['geometrySHA']==au.H(V0.tobytes())and cand['geometrySHA']==au.H(V1.tobytes())
rows=[]
for k,old in base['rows'].items():
 new=cand['rows'][k];a0={tuple(x[:2]):x[2]for x in old['actual']};a1={tuple(x[:2]):x[2]for x in new['actual']};pairs=a0.keys()|a1.keys()
 if not pairs:continue
 W0=W1=None
 if k=='self':G=F;W0=V0;W1=V1
 else:G,W0,_=au.neighbor(a,k);W1=W0
 q0=au.tri_q(V0);q1=au.tri_q(V1);p0=au.tri_q(W0);p1=au.tri_q(W1);meas=[]
 for i,j in sorted(pairs):
  t0,n0=au.classifyQ([q0(int(v))for v in F[i]],[p0(int(v))for v in G[j]]);t1,n1=au.classifyQ([q1(int(v))for v in F[i]],[p1(int(v))for v in G[j]])
  assert t0==a0.get((i,j),'separated')and t1==a1.get((i,j),'separated')
  l0=math.sqrt(float(n0))/.00555 if t0=='segment' else 0.;l1=math.sqrt(float(n1))/.00555 if t1=='segment' else 0.
  if t0=='segment' or t1=='segment':meas.append((i,j,t0,t1,l0,l1,(t0==t1=='segment'and n1>n0),(t0==t1=='segment'and n1<n0)))
 source0={tuple(x[:2])for x in old.get('newSourceSeparated',[])};source1={tuple(x[:2])for x in new.get('newSourceSeparated',[])}
 row={'muscle':k,'pairCountBefore':len(a0),'pairCountAfter':len(a1),'sumAllSegmentsBeforeMm':sum(x[4]for x in meas),'sumAllSegmentsAfterMm':sum(x[5]for x in meas),'sumSourceSeparatedBeforeMm':sum(x[4]for x in meas if tuple(x[:2])in source0),'sumSourceSeparatedAfterMm':sum(x[5]for x in meas if tuple(x[:2])in source1),'segmentSquaredExactIncreased':sum(x[6]for x in meas),'segmentSquaredExactDecreased':sum(x[7]for x in meas),'maxIncreaseMm':max((x[5]-x[4]for x in meas),default=0.),'maxDecreaseMm':max((x[4]-x[5]for x in meas),default=0.)}
 rows.append(row);print(k,[(x,row[x])for x in row if x!='muscle'],flush=True)
(D/'results'/f'{tag}-{a:g}-segment-diagnostic.json').write_text(json.dumps({'scope':__doc__,'kind':kind,'angle':a,'tag':tag,'rows':rows,'releaseReady':False},indent=2))
