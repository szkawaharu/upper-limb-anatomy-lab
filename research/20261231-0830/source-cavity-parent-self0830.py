"""Independent exact non-adjacent triangle intersections of enclosing
positive source components that contain negative shells. Source topology
alone is not a geometric material certification."""
from pathlib import Path
import numpy as np,json,subprocess
from fractions import Fraction as Q
D=Path('work0330');O=Path('work0830/results');P=O/'component-mesh'/'audit';r=json.load(open(O/'source-cavity-rays0830.json'));pairs=sorted(set((x['muscle'],x['positiveComponent'])for x in r['rows']));code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);cl=ns['classifyQ'];out=[]
for k,i in pairs:
 v=P/f'{k}-{i}.f32';f=P/f'{k}-{i}.u32';V=np.fromfile(v,'<f4').reshape(-1,3);F=np.fromfile(f,'<u4').reshape(-1,3);tmp=P/f'{k}-{i}-self-broad.u32';subprocess.check_output([str(D/'strict-broad0330'),str(v),str(f),'self',str(tmp)],text=True);p=np.fromfile(tmp,'<u4').reshape(-1,2);q=[tuple(Q.from_float(float(x))for x in a)for a in V];hits=[]
 for a,b in p:
  ty,_=cl([q[t]for t in F[a]],[q[t]for t in F[b]])
  if ty!='separated':hits.append([int(a),int(b),ty])
 row={'muscle':k,'positiveComponent':i,'triangles':len(F),'broadPairs':len(p),'exactNonadjacentHits':hits};out.append(row);print(k,i,len(F),len(p),len(hits),flush=True)
(O/'source-cavity-parent-self0830.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},separators=(',',':')))
