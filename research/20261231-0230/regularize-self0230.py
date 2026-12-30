"""Exact affected source-face self-intersection comparison at five measured
poses (relative stock, not proof of absolute no self intersection)."""
from pathlib import Path
import numpy as np,hashlib,json,subprocess,importlib.util
from fractions import Fraction as Q
from functools import lru_cache
import sys
D=Path('work0230trap');R=Path('/tmp/stock-trap0230/reference');O=D/'regularize-self';O.mkdir(exist_ok=True);H=lambda x:hashlib.sha256(x).hexdigest()
F=np.fromfile(R/'v59TrapUpper-faces.bin','<u4').reshape(-1,3);X=np.fromfile(R/'v59TrapUpper-rest.bin','<f4').reshape(-1,3)
s=Path('work0700/repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
spec=importlib.util.spec_from_file_location('shared',D/'exact-shared-f641600.py');shared=importlib.util.module_from_spec(spec);spec.loader.exec_module(shared)
mode=sys.argv[1];a=float(sys.argv[2]);V=np.fromfile(Path('/tmp/trap-field-diagnostic0230')/f'v59TrapUpper-{a:g}.f32','<f4').reshape(-1,3);P=np.fromfile(D/f'regularize-{mode}-{a:g}.f32','<f4').reshape(-1,3);active=np.any(V[F]!=P[F],axis=(1,2));ids=np.flatnonzero(active)
pfx=O/f'{mode}-{a:g}';ff=Path(str(pfx)+'-affected.u32');F[ids].tofile(ff);allf=R/'v59TrapUpper-faces.bin';pairs=shared.pair_list(F,active)
inv=[]
for tag,Z in [('stock',V),('candidate',P)]:
 f=Path(str(pfx)+f'-{tag}.f64');Z.astype('<f8').tofile(f);out=Path(str(pfx)+f'-{tag}-pairs.u32')
 b=json.loads(subprocess.check_output([str(D/'strict-triangle-f641600'),str(f),str(ff),str(f),str(allf),str(out)],text=True));p=np.fromfile(out,'<u4').reshape(-1,2);assert len(p)==b['exactCandidates'];hits=set();unc=set()
 @lru_cache(None)
 def q(i):return tuple(Q.from_float(float(v))for v in Z[i])
 seen=set()
 for i,j in p:
  i,j=int(ids[i]),int(j)
  if i==j or set(F[i])&set(F[j]):continue
  pair=tuple(sorted((i,j)))
  if pair in seen:continue
  seen.add(pair);ty,_=classifyQ([q(int(k))for k in F[i]],[q(int(k))for k in F[j]])
  if ty=='degenerate':unc.add(pair)
  elif ty!='separated':hits.add(pair)
 sh=shared.audit(Z,F,pairs);shw={tuple(x['pair'])for x in sh['witnesses']}
 inv.append((hits,unc,shw,sh,b))
s,u,h,sh,b=inv[0];c,v,k,kh,kb=inv[1]
row={'scope':__doc__,'mode':mode,'angle':a,'stockSHA':H(V.tobytes()),'candidateSHA':H(P.tobytes()),'affectedFaces':len(ids),'nonadjacent':{'before':len(s),'after':len(c),'added':sorted(c-s),'removed':sorted(s-c),'unresolvedBefore':sorted(u),'unresolvedAfter':sorted(v)},'shared':{'before':len(h),'after':len(k),'added':sorted(k-h),'removed':sorted(h-k),'pairs':len(pairs),'stockCounts':sh['counts'],'candidateCounts':kh['counts']},'releaseReady':False}
(Path(str(pfx)+'.json')).write_text(json.dumps(row,indent=2));print(mode,a,'nonadjacent',len(s),len(c),len(c-s),len(s-c),'shared',len(h),len(k),len(k-h),len(h-k),'unc',len(u),len(v))
