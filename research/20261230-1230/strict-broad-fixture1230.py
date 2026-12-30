"""Independent exhaustive exact rational witnesses for BVH completeness."""
import numpy as np,subprocess,json,itertools,hashlib
from pathlib import Path
from fractions import Fraction as Q
D=Path('../../work1230/results');R=Path('research');t=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(t[t.index('def add('):t.index('# Reuse original source')],'exact helper','exec'))
rng=np.random.default_rng(1230);V=np.r_[rng.normal(size=(60,3,3)).reshape(-1,3),np.array([[0,0,0],[2,0,0],[0,2,0],[0,0,0],[2,0,0],[2,-1,0],[0.5,0,-1],[.5,0,1],[.5,1,0],[10,0,0],[10,0,0],[10,0,0],[0,0,0],[1,0,0],[0,1,0],[1e6,0,0],[1e6,1,0],[1e6,0,1]])].astype('<f4');F=np.arange(len(V),dtype='<u4').reshape(-1,3)
# Include index-adjacency and duplicate coordinate but distinct IDs.
F=np.r_[F,np.array([[180,181,185],[180,181,182],[180,184,185]],dtype='<u4')]
v=D/'strict-fixture.f32';f=D/'strict-fixture.u32';V.tofile(v);F.tofile(f)
p=D/'strict-fixture-output.u32';r=json.loads(subprocess.check_output([str(D/'strict-triangle-broad1230'),str(v),str(f),'self',str(p)],text=True));pairs=np.fromfile(p,'<u4').reshape(-1,2);got=set(map(tuple,pairs.tolist()));assert len(got)==len(pairs)
hits=set();aabb=0;shared=0;separated=0
for i,j in itertools.combinations(range(len(F)),2):
 a,b=V[F[i]],V[F[j]];ok=((a.min(0)<=b.max(0))&(b.min(0)<=a.max(0))).all()
 if not ok:continue
 aabb+=1
 if len(set(F[i])&set(F[j])):shared+=1;continue
 ty,_=classify(a,b)
 if ty!='separated':hits.add((i,j))
 else:separated+=1
assert hits<=got and r['aabbPairs']==aabb and r['sharedExcluded']==shared and r['exactCandidates']==len(got)
row={'fixtureTriangles':len(F),'exhaustiveAABB':aabb,'trueOrDegenerateExactCandidates':len(hits),'broad':r,'missing':len(hits-got),'duplicateOutput':len(pairs)-len(got)}
print(row);(D/'strict-broad-fixture1230.json').write_text(json.dumps(row,indent=2))
