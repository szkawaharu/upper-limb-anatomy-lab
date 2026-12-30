"""Exact source intersections between negative shells in the same muscle.
No nested cavity material assumption made if shells touch or contain each other."""
from pathlib import Path
import numpy as np,json,subprocess,itertools
from fractions import Fraction as Q
D=Path('work0330');O=Path('work0830/results');P=O/'component-mesh'/'audit';r=json.load(open(O/'source-cavity-rays0830.json'))['rows'];s=[]
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);cl=ns['classifyQ']
for k in sorted(set(x['muscle']for x in r)):
 a=[x['negativeComponent']for x in r if x['muscle']==k]
 for i,j in itertools.combinations(a,2):
  pv,pf=P/f'{k}-{i}.f32',P/f'{k}-{i}.u32';qv,qf=P/f'{k}-{j}.f32',P/f'{k}-{j}.u32';V=np.fromfile(pv,'<f4').reshape(-1,3);F=np.fromfile(pf,'<u4').reshape(-1,3);W=np.fromfile(qv,'<f4').reshape(-1,3);G=np.fromfile(qf,'<u4').reshape(-1,3);separate=np.any(V.max(0)<W.min(0))or np.any(W.max(0)<V.min(0));hits=[]
  if not separate:
   tmp=P/'sibling.u32';subprocess.check_output([str(D/'strict-broad0330'),str(pv),str(pf),str(qv),str(qf),str(tmp)],text=True)
   vv=[tuple(Q.from_float(float(v))for v in x)for x in V];ww=[tuple(Q.from_float(float(v))for v in x)for x in W]
   for a,b in np.fromfile(tmp,'<u4').reshape(-1,2):
    ty,_=cl([vv[x]for x in F[a]],[ww[x]for x in G[b]])
    if ty!='separated':hits.append([int(a),int(b),ty])
  s.append({'muscle':k,'components':[i,j],'AABBDisjoint':bool(separate),'exactTriangleHits':hits});print(k,i,j,'AABB disjoint',separate,'hits',len(hits),flush=True)
(O/'source-cavity-sibling0830.json').write_text(json.dumps({'scope':__doc__,'rows':s,'releaseReady':False},indent=2))
