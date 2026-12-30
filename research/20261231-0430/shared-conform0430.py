"""Exact actual shared-feature audit for refined source topology. Classify
every actual extra/shared witness using exact source dyadic or stored
non-dyadic rational coordinates. Ratios and topology acceptance separate."""
from pathlib import Path
from fractions import Fraction as Q
from functools import lru_cache
import numpy as np,json,gzip,importlib.util,sys
D=Path('work0430/results');tag=sys.argv[1];src=Path('work0330/repo/research/20261230-1100/exact-shared-feature1100.py');sp=importlib.util.spec_from_file_location('shared',src);m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];rows=[]
for k in keys:
 P=D/f'{k}-{tag}';F=np.fromfile(str(P)+'-faces.u32','<u4').reshape(-1,3);Y=np.fromfile(str(P)+'-posed.f32','<f4').reshape(-1,3);X=np.fromfile(str(P)+'-rest.f64','<f8').reshape(-1,3);side=Path(str(P)+'-exact.json.gz');extra={}
 if side.exists():
  q=json.loads(gzip.decompress(side.read_bytes()));n=q['originalConformVertices'];extra={i+n:tuple(Q(v)for v in z['exactWorld'])for i,z in enumerate(q['sourceExactNew'])}
 @lru_cache(None)
 def x(i):return extra[i]if i in extra else tuple(Q.from_float(float(v))for v in X[i])
 class Source:
  def __getitem__(self,i):return x(int(i))
 src=Source();p=m.pair_list(F);r=m.audit(Y,F,p);new=[];unc=[];counts={}
 for z in r['witnesses']:
  i,j=z['pair'];a=tuple(map(int,F[i]));b=tuple(map(int,F[j]));norm=lambda f:m.cross(m.sub(src[f[1]],src[f[0]]),m.sub(src[f[2]],src[f[0]]));label=m.relation(src,a,b,norm(a),norm(b));counts[label]=counts.get(label,0)+1
  if label.startswith('ok'):new.append({'pair':[i,j],'source':label,'actual':z['kind']})
  elif label in ('degenerate','invalid-cut')or z['kind']in ('degenerate','invalid-cut'):unc.append({'pair':[i,j],'source':label,'actual':z['kind']})
  elif label!=z['kind']:new.append({'pair':[i,j],'source':label,'actual':z['kind']})
 row={'muscle':k,'actualWitnesses':len(r['witnesses']),'actualCounts':r['counts'],'sourceAtActualWitnesses':counts,'newOrChangedSourceWitnesses':len(new),'unresolved':len(unc),'newWitnesses':new,'unresolvedWitnesses':unc};rows.append(row);print(k,len(new),len(unc),flush=True);(D/f'{tag}-sharedfeature0430.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'rows':rows,'releaseReady':False},indent=2))
