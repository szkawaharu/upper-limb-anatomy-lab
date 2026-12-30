"""Exact relative static self and 16-muscle audit on historical trap topology.
The constrained rhomboid minor is immutable in both baseline and candidate. No bone/continuum/device or release approval."""
import numpy as np,json,hashlib,sys,time,subprocess,importlib.util
from fractions import Fraction as Q
from pathlib import Path
from functools import lru_cache
D=Path('work0300');R=Path('/tmp/stock-trap0300');A=D/'payload';K='v59TrapUpper';S=.00555;F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1')!=0
src=Path(D/'repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
spec=importlib.util.spec_from_file_location('shared',D/'repo/research/20261230-1100/exact-shared-feature1100.py');shared=importlib.util.module_from_spec(spec);spec.loader.exec_module(shared)
H=lambda b:hashlib.sha256(b).hexdigest();receipt=json.load(open(R/'receipt.json'));assert receipt['allPassed']
def get(a,tag):
 if tag=='base':return np.fromfile(A/f'trap-{a:g}.f32','<f4').reshape(-1,3)
 return np.fromfile(D/'results'/f'{tag}-{a:g}.f32','<f4').reshape(-1,3)
def neighbor(a,k):
 G=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);Y=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3)
 if k=='v58RhomboidMinor':W=np.fromfile(D/'results'/f'coupled-v4-rest-8-{a:g}.f32','<f4').reshape(-1,3)
 else:W=np.fromfile(R/f'{k}-{a:g}.f32','<f4').reshape(-1,3)
 return G,W,Y
def tri_q(Z):
 @lru_cache(None)
 def q(i):return tuple(Q.from_float(float(v))for v in Z[i])
 return q
def scan(V,G,W,run,tag,self_=False):
 p=run/'rhomb.f32';F.tofile(run/'F.u32');V.tofile(p);out=run/f'{tag}-pairs.u32'
 if self_:args=[str(D/'strict-broad0300'),str(p),str(run/'F.u32'),'self',str(out)]
 else:
  g=run/f'{tag}-faces.u32';z=run/f'{tag}.f32';G.tofile(g);W.tofile(z);args=[str(D/'strict-broad0300'),str(p),str(run/'F.u32'),str(z),str(g),str(out)]
 b=json.loads(subprocess.check_output(args,text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==b['exactCandidates'];q=tri_q(V);w=q if self_ else tri_q(W);ok={};unc=[]
 for ii,jj in pairs:
  i,j=int(ii),int(jj);ty,_=classifyQ([q(int(k))for k in F[i]],[w(int(k))for k in G[j]])
  if ty=='degenerate':unc.append([i,j])
  elif ty!='separated':ok[(i,j)]=ty
 return ok,unc,b
def audit(a,tag):
 V=get(a,tag);stock=get(a,'base');assert np.array_equal(V[C],stock[C]);run=D/f'trap-audit-{tag}-{a:g}';run.mkdir(exist_ok=True);results={};q0=tri_q(X)
 for p in receipt['source']:
  k=p['id']
  if k==K:continue
  G,W,Y=neighbor(a,k);ok,unc,b=scan(V,G,W,run,k);yq=tri_q(Y);rest=[]
  for (i,j),ty in ok.items():
   U=[yq(int(v))for v in G[j]]
   T=[tuple(x*Q(111,20000)for x in q0(int(v)))for v in F[i]]
   t,_=classifyQ(T,U)
   if t=='separated':rest.append([i,j,ty])
   if t=='degenerate':unc.append([i,j])
  results[k]={'actual':[[i,j,v]for (i,j),v in sorted(ok.items())],'newSourceSeparated':rest,'unresolved':unc}
  print(tag,a,k,len(ok),len(rest),len(unc),flush=True)
 ok,unc,b=scan(V,F,V,run,'self',True)
 active=np.any(V[F]!=stock[F],axis=(1,2));sh=shared.audit(V,F,None if tag=='base' else shared.pair_list(F,active))
 results['self']={'actual':[[i,j,v]for (i,j),v in sorted(ok.items())],'unresolved':unc,'sharedWitness':sh['witnesses'],'sharedCounts':sh['counts']}
 out={'scope':__doc__,'angle':a,'tag':tag,'geometrySHA':H(V.tobytes()),'protected':int(C.sum()),'rows':results,'releaseReady':False};(run/'receipt.json').write_text(json.dumps(out,separators=(',',':')))
 return out
def compare(a,tag):
 old=json.load(open(D/f'trap-audit-base-{a:g}/receipt.json'));new=json.load(open(D/f'trap-audit-{tag}-{a:g}/receipt.json'));rows=[]
 for k,o in old['rows'].items():
  n=new['rows'][k];A={tuple(v[:2]):v[2]for v in o['actual']};B={tuple(v[:2]):v[2]for v in n['actual']};rank={'point':0,'segment':1,'area':2};added=sorted(B.keys()-A.keys());removed=sorted(A.keys()-B.keys());increased=sorted([x for x in A.keys()&B.keys()if rank[B[x]]>rank[A[x]]]);row={'muscle':k,'stockActual':len(A),'candidateActual':len(B),'added':added,'removed':removed,'higherDimension':increased,'stockUnresolved':len(o['unresolved']),'candidateUnresolved':len(n['unresolved'])}
  if k=='self':
   ss={tuple(x['pair'])for x in o['sharedWitness']};cc={tuple(x['pair'])for x in n['sharedWitness']};row['sharedAdded']=sorted(cc-ss);row['sharedRemoved']=sorted(ss-cc)
  if k=='v58Levator':
   s={tuple(v[:2])for v in o['newSourceSeparated']};c={tuple(v[:2])for v in n['newSourceSeparated']};row.update(sourceSeparatedBefore=len(s),sourceSeparatedAfter=len(c),sourceSeparatedAdded=sorted(c-s),sourceSeparatedRemoved=sorted(s-c))
  rows.append(row)
 res={'scope':__doc__,'a':a,'tag':tag,'rows':rows,'releaseReady':False};(D/'results'/f'{tag}-{a:g}-comparison.json').write_text(json.dumps(res,indent=2))
 print('REL',a,tag,[(x['muscle'],len(x['added']),len(x['removed']),len(x['higherDimension']),len(x.get('sharedAdded',[])),x.get('sourceSeparatedBefore'),x.get('sourceSeparatedAfter'))for x in rows if x['added']or x['removed']or x.get('sharedAdded')],flush=True);return res
if __name__=='__main__':
 a=float(sys.argv[1]);tag=sys.argv[2];audit(a,tag)
 if tag!='base':compare(a,tag)
