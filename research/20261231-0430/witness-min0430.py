"""Find smallest isolated source barycentric subdivision that removes each
of the five-muscle common-map source-separated parent witnesses.
Exact dyadic actual Float32 tests; not yet a conforming mesh."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,importlib.util
D=Path('work0400');O=Path('work0430/results');R=Path('/tmp/stock-trap0330/reference')
sp=importlib.util.spec_from_file_location('common',Path('work0430/common-map0430.py'));cm=importlib.util.module_from_spec(sp);sp.loader.exec_module(cm)
keys=cm.keys5;xs=[np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)for k in keys];fs=[np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3)for k in keys]
src=Path('work0330/repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
base=D/'results';r0=json.load(open(base/'exact-shared-fit-0.5-local0.8-local2.5-30-whole/receipt.json'));r1=json.load(open(base/'exact-shared-fit-0.5-local0.8-local2.5-30-self/receipt.json'))
pairs=[]
for r in r0['rows']+r1['rows']:
 if not all(k in keys for k in r['pair']):continue
 i,j=[keys.index(k)for k in r['pair']]
 for f,g,_ in r['newWitness']:pairs.append((i,j,f,g))
print('pairs',len(pairs),flush=True)
def grid(n):
 ids={};p=[]
 for i in range(n+1):
  for j in range(n+1-i):
   ids[(i,j)]=len(p);p.append([1-(i+j)/n,i/n,j/n])
 f=[]
 for i in range(n):
  for j in range(n-i):
   f.append([ids[(i,j)],ids[(i+1,j)],ids[(i,j+1)]])
   if i+j<n-1:f.append([ids[(i+1,j)],ids[(i+1,j+1)],ids[(i,j+1)]])
 return np.array(p),np.array(f)
def exact(z):return [tuple(Q.from_float(float(v))for v in t)for t in z]
remain=pairs.copy();levels={};hist=[]
for n in (1,2,4,8,16,32):
 if not remain:break
 p,f=grid(n);faces=sorted(set((i,fi)for i,j,fi,fj in remain)|set((j,fj)for i,j,fi,fj in remain));coords=np.concatenate([p@xs[i][fs[i][fi]]for i,fi in faces]);y=cm.realmap(coords);m={q:y[i*len(p):(i+1)*len(p)]for i,q in enumerate(faces)};found=[];rr=[]
 for i,j,fi,fj in remain:
  u=m[(i,fi)];v=m[(j,fj)];T=u[f];U=v[f];lo=T.min(1);hi=T.max(1);l0=U.min(1);h0=U.max(1);cand=np.argwhere(((lo[:,None]<=h0[None])&(hi[:,None]>=l0[None])).all(2));ex=exact(u);ey=exact(v);hit=0
  for ti,tj in cand:
   ty,_=classifyQ([ex[q]for q in f[ti]],[ey[q]for q in f[tj]])
   if ty!='separated':hit+=1
  if hit:found.append((i,j,fi,fj))
  else:levels[(i,j,fi,fj)]=n
  rr.append({'pair':[keys[i],keys[j],fi,fj],'childHits':hit})
 hist.append({'division':n,'tested':len(remain),'remain':len(found),'rows':rr});remain=found;print(n,len(remain),flush=True)
 q={'scope':__doc__,'tag':'shared-five-30','parentWitnesses':len(pairs),'history':hist,'minimumResolvedDivisions':[{'pair':[keys[i],keys[j],fi,fj],'division':n}for (i,j,fi,fj),n in sorted(levels.items())],'unresolved':[ [keys[i],keys[j],fi,fj]for i,j,fi,fj in remain],'releaseReady':False};(O/'witness-min0430.json').write_text(json.dumps(q,indent=2))
