"""Historical refined upper trap topology: exact nonadjacent and shared
feature static self audit, source-relative as independent actual geometry
readback. No bone/volume, continuum or device pass."""
from pathlib import Path
import numpy as np,json,importlib.util,sys,hashlib,subprocess
from fractions import Fraction as Q
from functools import lru_cache
D=Path('work0300');A=D/'payload';F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);a=float(sys.argv[1]);tag=sys.argv[2];S=.00555
src=(D/'repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
spec=importlib.util.spec_from_file_location('shared',D/'repo/research/20261230-1100/exact-shared-feature1100.py');shared=importlib.util.module_from_spec(spec);spec.loader.exec_module(shared)
P=A/f'trap-{a:g}.f32' if tag=='base' else D/'results'/f'{tag}-{a:g}.f32';V=np.fromfile(P,'<f4').reshape(-1,3);O=D/f'trap-self-{tag}-{a:g}';O.mkdir(exist_ok=True);out=O/'pairs.u32';b=json.loads(subprocess.check_output([str(D/'strict-broad0300'),str(P),str(A/'trap-faces.u32'),'self',str(out)],text=True));p=np.fromfile(out,'<u4').reshape(-1,2);assert len(p)==b['exactCandidates']
@lru_cache(None)
def q(i):return tuple(Q.from_float(float(x))for x in V[i])
@lru_cache(None)
def x0(i):return tuple(Q.from_float(float(x))for x in X[i])
hit=[];new=[];unc=[]
for i,j in p:
 i,j=int(i),int(j);fa=F[i];fb=F[j];ty,_=classifyQ([q(int(k))for k in fa],[q(int(k))for k in fb])
 if ty=='separated':continue
 if ty=='degenerate':unc.append([i,j]);continue
 hit.append([i,j,ty]);st,_=classifyQ([x0(int(k))for k in fa],[x0(int(k))for k in fb])
 if st=='separated':new.append([i,j,ty])
 elif st=='degenerate':unc.append([i,j])
hs=shared.audit(V,F);r={'scope':__doc__,'angle':a,'tag':tag,'geometrySHA':hashlib.sha256(P.read_bytes()).hexdigest(),'nonadjacent':hit,'sourceSeparated':new,'unresolved':unc,'sharedWitness':hs['witnesses'],'sharedCounts':hs['counts'],'releaseReady':False};(O/'receipt.json').write_text(json.dumps(r,separators=(',',':')));print(a,tag,'nonadjacent',len(hit),'new',len(new),'unc',len(unc),'shared',len(hs['witnesses']),flush=True)
