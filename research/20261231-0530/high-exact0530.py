"""Exact dyadic triangle contact: four same-anchor neighboring muscles,
with their original source mesh identity. New source-separated pair and
dimension-increase witnesses retained. Optional upper trapezius refined
source is exact rational scaled from original mm. Static only."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
import numpy as np,json,hashlib,subprocess,sys,itertools,time
D=Path('work0330');A=D/'payload';R=Path('/tmp/stock-trap-high0330');O=Path('work0530/results');a=int(sys.argv[1]);tag=sys.argv[2];mode=sys.argv[3];P=O/f'exact-{tag}-{a}-{mode}';P.mkdir(exist_ok=True);S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];parts=[]
changed=set(keys+['v59TrapUpper'])
if mode in ('upper','all','multi'):keys=['v59TrapUpper']+keys
if mode=='whole':keys=['v59TrapUpper']+keys+[q['id']for q in json.load(open(R/'receipt.json'))['source']if q['id'] not in changed]
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
for k in keys:
 if k=='v59TrapUpper':
  G=A/'trap-faces.u32';X=A/'trap-rest-mm.f64';V=O/f'{k}-{tag}-{a}.f32' if tag.startswith('multi-') else D/'results/ribcurl-cut-12-4-135.f32';srcscale=S;srcdtype='<f8'
 else:
  G=R/'reference'/f'{k}-faces.bin';X=R/'reference'/f'{k}-rest.bin';V=R/f'{k}-{a}.f32' if tag=='stock' or k not in changed else O/f'{k}-{tag}-{a}.f32';srcscale=Q(1);srcdtype='<f4'
 f=np.fromfile(G,'<u4').reshape(-1,3);x=np.fromfile(X,srcdtype).reshape(-1,3);v=np.fromfile(V,'<f4').reshape(-1,3)
 def xq(z,scale):return tuple(Q.from_float(float(t))*scale for t in z)
 parts.append({'id':k,'G':G,'V':V,'F':f,'X':x,'P':v,'Xq':[xq(z,srcscale)for z in x],'Vq':[xq(z,Q(1))for z in v]})
pairs=list(itertools.combinations(parts,2))
if mode=='upper':pairs=[(p,q)for p,q in pairs if p['id']=='v59TrapUpper']
if mode=='self':pairs=[(p,p)for p in parts]
if mode=='whole':pairs=[(p,q)for p,q in pairs if p['id'] in changed or q['id'] in changed]
rows=[];previous=json.load(open(Path('work0500/results')/f'exact-chartbest-{a}-{mode}'/'receipt.json'))['rows'];cached={tuple(r['pair']):r for r in previous};reused=0
for p,q in pairs:
 k,l=p['id'],q['id'];prev=cached.get((k,l));shas=[H(p['V'].read_bytes()),H(q['V'].read_bytes())]
 if prev is not None and prev['candidateSHAs']==shas:
  rows.append({**prev,'reusedExactSameBytes':True});reused+=1;print('REUSED',k,l,flush=True);continue
 out=P/f'{k}-{l}.u32';args=[str(D/'strict-broad0330'),str(p['V']),str(p['G'])]
 if p is q:args+=['self',str(out)]
 else:args+=[str(q['V']),str(q['G']),str(out)]
 broad=json.loads(subprocess.check_output(args,text=True));z=np.fromfile(out,'<u4').reshape(-1,2);assert len(z)==broad['exactCandidates'];new=[];inc=[];unc=[];hits=[];counts=Counter()
 for i,j in z:
  i,j=int(i),int(j);f=p['F'][i];g=q['F'][j];ty,_=classifyQ([p['Vq'][v]for v in f],[q['Vq'][v]for v in g]);counts['act-'+ty]+=1
  if ty=='separated':continue
  if ty=='degenerate':unc.append([i,j]);continue
  st,_=classifyQ([p['Xq'][v]for v in f],[q['Xq'][v]for v in g]);counts['src-'+st]+=1;hits.append([i,j,st,ty])
  if st=='separated':new.append([i,j,ty])
  elif st=='degenerate':unc.append([i,j])
  elif {'point':0,'segment':1,'area':2}[ty]>{'point':0,'segment':1,'area':2}[st]:inc.append([i,j,st,ty])
 row={'pair':[k,l],'candidateSHAs':[H(p['V'].read_bytes()),H(q['V'].read_bytes())],'counts':dict(counts),'newSourceSeparated':len(new),'increased':len(inc),'unresolved':len(unc),'newWitness':new,'increasedWitness':inc,'unresolvedWitness':unc,'actualHits':hits};rows.append(row);print(tag,a,k,l,len(new),len(inc),len(unc),len(hits),flush=True);(P/'receipt.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'angle':a,'mode':mode,'rows':rows,'reusedExactSameBytes':reused,'releaseReady':False},separators=(',',':')))
(P/'receipt.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'angle':a,'mode':mode,'rows':rows,'reusedExactSameBytes':reused,'releaseReady':False},separators=(',',':')));print('COMPLETE',tag,a,mode,sum(r['newSourceSeparated']for r in rows),sum(r['increased']for r in rows),sum(r['unresolved']for r in rows),flush=True)
