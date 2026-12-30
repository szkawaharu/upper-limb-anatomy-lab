"""Exact dyadic pointwise check of conservative swept unresolved pairs.
Positive witness proves a contact at that interpolation fraction; absence
at samples does not certify entire path. Fixed actual pose, not angle motion."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,sys
D=Path('work0330');O=Path('work0700/results');tag=sys.argv[1];a=int(sys.argv[2]);R=Path('/tmp/stock-trap-high0330')if a>=135 else Path('/tmp/stock-trap0330');mid='v60DeltMid';p=O/f'swept-{tag}-{a}/receipt.json';rows=json.load(open(p))['rows'];m=json.load(open('work0500/render-payload/moving-manifest0500.json'))
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);classifyQ=ns['classifyQ']
X=np.fromfile(R/f'{mid}-{a}.f32','<f4').reshape(-1,3);Y=np.fromfile(O/f'{mid}-{tag}-{a}.f32','<f4').reshape(-1,3);F=np.fromfile(R/'reference'/f'{mid}-faces.bin','<u4').reshape(-1,3)
def q(x):return tuple(Q.from_float(float(v))for v in x)
def lerp(a,b,t):return tuple(u+(v-u)*t for u,v in zip(a,b))
report=[]
for row in rows:
 k=row['muscle']
 if not row['unresolvedPairs']:continue
 f=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);V=np.fromfile(R/f'{k}-{a}.f32','<f4').reshape(-1,3)
 if a==135:
  q0=next((q0 for q0 in m['rows']if q0['kind']==k and q0['angle']==135 and 'moving'in q0['modes']),None)
  if q0:
   V=np.fromfile(Path('work0500/render-payload')/q0['file'],'<f4').reshape(-1,3)
   if k=='v59TrapUpper':f=np.fromfile(D/'payload/trap-faces.u32','<u4').reshape(-1,3)
 for i,j in row['unresolvedPairs']:
  A0=[q(x)for x in X[F[i]]];A1=[q(x)for x in Y[F[i]]];B0=[q(x)for x in V[f[j]]];B1=[q(x)for x in Y[f[j]]]if k==mid else B0
  hit=[];samples=0
  # first sample 1/32 then finer 1/1024 if no witness
  seen=set()
  for n in (32,256,1024):
   for t in (Q(i,n) for i in range(1,n)):
    if t in seen:continue
    seen.add(t);samples+=1;ty,_=classifyQ([lerp(x,y,t)for x,y in zip(A0,A1)],[lerp(x,y,t)for x,y in zip(B0,B1)])
    if ty!='separated':hit.append({'fraction':str(t),'type':ty})
   if hit:break
  e={'muscle':k,'pair':[i,j],'samples':samples,'hits':hit};report.append(e);print(e,flush=True)
(O/f'{tag}-{a}-swept-exact-witness0700.json').write_text(json.dumps({'scope':__doc__,'rows':report,'releaseReady':False},indent=2))
