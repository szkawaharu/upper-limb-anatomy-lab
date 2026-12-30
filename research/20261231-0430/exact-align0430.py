"""Exact actual dyadic child-triangle and original source parent identity
contact audit. Distinguishes remaining old parent witnesses, NEW parent
witnesses, and source-separated child contacts inside source-contacting
parents. No contact gate relaxed or inferred from count reduction."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
import numpy as np,json,hashlib,subprocess,sys,itertools,time,gzip
D=Path('work0330');A=D/'payload';R=Path('/tmp/stock-trap0330');O=Path('work0430/results');tag=sys.argv[1];mode=sys.argv[2];P=O/f'exact-{tag}-{mode}';P.mkdir(exist_ok=True);S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
oldtag='shared-fit-0.5-local0.8-local2.5';oldD=Path('work0400/results');oldr=json.load(open(oldD/f'exact-{oldtag}-30-{"self" if mode=="self" else "whole"}/receipt.json'));old={tuple(r['pair']):{tuple(x[:2])for x in r['newWitness']}for r in oldr['rows']}
keys5=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];changed=set(keys5+['v59TrapUpper']);keys=keys5.copy() if mode in ('inner','self')else ['v59TrapUpper']+keys5+[q['id']for q in json.load(open(R/'receipt.json'))['source']if q['id'] not in changed];parts=[]
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
for k in keys:
 if k=='v59TrapUpper':
  g0=A/'trap-faces.u32';x0=A/'trap-rest-mm.f64';g=g0;x=x0;v=D/'results/dynslab-centroids-middle-30.f32';scale=S;dt='<f8';par=None
 else:
  g0=R/'reference'/f'{k}-faces.bin';x0=R/'reference'/f'{k}-rest.bin';scale=Q(1)
  if k in keys5:
   base=O/f'{k}-{tag}';g=Path(str(base)+'-faces.u32');x=Path(str(base)+'-rest.f64');v=Path(str(base)+'-posed.f32');dt='<f8';par=np.fromfile(str(base)+'-parents.u32','<u4')
  else:g=g0;x=x0;v=R/f'{k}-30.f32';dt='<f4';par=None
 f=np.fromfile(g,'<u4').reshape(-1,3);xx=np.fromfile(x,dt).reshape(-1,3);vv=np.fromfile(v,'<f4').reshape(-1,3);f0=np.fromfile(g0,'<u4').reshape(-1,3);xx0=np.fromfile(x0,'<f8'if k=='v59TrapUpper' else '<f4').reshape(-1,3)
 if par is None:par=np.arange(len(f),dtype='<u4')
 assert len(par)==len(f);exactnew={}
 if k in keys5:
  side=Path(str(O/f'{k}-{tag}')+'-exact.json.gz')
  if side.exists():
   s=json.loads(gzip.decompress(side.read_bytes()));n=s['originalConformVertices'];exactnew={n+i:tuple(Q(x)for x in row['exactWorld'])for i,row in enumerate(s['sourceExactNew'])};assert len(exactnew)+n==len(xx)
 parts.append({'exactnew':exactnew,'id':k,'G':g,'V':v,'F':f,'X':xx,'P':vv,'F0':f0,'X0':xx0,'par':par,'scale':scale})
pairs=list(itertools.combinations(parts,2))if mode!='self'else[(p,p)for p in parts]
if mode=='whole':pairs=[(p,q)for p,q in pairs if p['id']in changed or q['id']in changed]
rows=[]
for p,q in pairs:
 k,l=p['id'],q['id'];out=P/f'{k}-{l}.u32';args=[str(D/'strict-broad0330'),str(p['V']),str(p['G'])]
 if p is q:args+=['self',str(out)]
 else:args+=[str(q['V']),str(q['G']),str(out)]
 broad=json.loads(subprocess.check_output(args,text=True));z=np.fromfile(out,'<u4').reshape(-1,2);assert len(z)==broad['exactCandidates']
 def xq(v,s):return tuple(Q.from_float(float(t))*s for t in v)
 @lru_cache(None)
 def pv(i):return xq(p['P'][i],Q(1))
 @lru_cache(None)
 def qv(i):return xq(q['P'][i],Q(1))
 @lru_cache(None)
 def px(i):return p['exactnew'][i]if i in p['exactnew']else xq(p['X'][i],p['scale'])
 @lru_cache(None)
 def qx(i):return q['exactnew'][i]if i in q['exactnew']else xq(q['X'][i],q['scale'])
 @lru_cache(None)
 def p0(i):return xq(p['X0'][i],p['scale'])
 @lru_cache(None)
 def q0(i):return xq(q['X0'][i],q['scale'])
 @lru_cache(None)
 def pt(i,j):return classifyQ([p0(int(v))for v in p['F0'][i]],[q0(int(v))for v in q['F0'][j]])[0]
 distinct=set();new=[];inc=[];unc=[];parentExisting=[];parentInc=set();parentAll=set();counts=Counter()
 for ii,jj in z:
  i,j=int(ii),int(jj);f=p['F'][i];g=q['F'][j];ty,_=classifyQ([pv(int(v))for v in f],[qv(int(v))for v in g]);counts['act-'+ty]+=1
  if ty=='separated':continue
  if ty=='degenerate':unc.append([i,j,'actual']);continue
  st,_=classifyQ([px(int(v))for v in f],[qx(int(v))for v in g]);counts['srcChild-'+st]+=1
  pi,pj=int(p['par'][i]),int(q['par'][j]);parent=(min(pi,pj),max(pi,pj))if p is q else(pi,pj);spt=pt(pi,pj);counts['srcParent-'+spt]+=1;parentAll.add(parent)
  if st=='degenerate'or spt=='degenerate':unc.append([i,j,'source']);continue
  if st=='separated':
   new.append([i,j,pi,pj,spt,ty])
   if spt=='separated':distinct.add(parent)
   else:parentExisting.append([i,j,pi,pj,spt,ty])
  elif {'point':0,'segment':1,'area':2}[ty]>{'point':0,'segment':1,'area':2}[st]:inc.append([i,j,pi,pj,st,ty])
  if spt!='separated'and {'point':0,'segment':1,'area':2}[ty]>{'point':0,'segment':1,'area':2}[spt]:parentInc.add(parent)
 orig=old.get((k,l),set());row={'pair':[k,l],'childSourceSeparated':len(new),'childDimensionIncreased':len(inc),'unresolved':len(unc),'sourceSeparatedParentIDs':len(distinct),'oldParentIDs':len(orig),'removedParentIDs':len(orig-distinct),'newParentIDs':len(distinct-orig),'sourceContactingParentChildSeparated':len(parentExisting),'sourceParentDimensionIncreased':len(parentInc),'counts':dict(counts),'childNewWitnesses':new,'childIncreasedWitnesses':inc,'unresolvedWitnesses':unc,'parentDistinctWitnesses':[list(x)for x in sorted(distinct)],'parentAddedWitnesses':[list(x)for x in sorted(distinct-orig)],'parentRemovedWitnesses':[list(x)for x in sorted(orig-distinct)],'parentIncreasedWitnesses':[list(x)for x in sorted(parentInc)]};rows.append(row)
 print(tag,k,l,'parent',len(orig),'->',len(distinct),'new',len(distinct-orig),'child',len(new),'within-source-contact',len(parentExisting),'inc',len(inc),'unc',len(unc),flush=True)
 result={'scope':__doc__,'tag':tag,'mode':mode,'rows':rows,'summary':{x:sum(r[x]for r in rows)for x in ('childSourceSeparated','childDimensionIncreased','unresolved','sourceSeparatedParentIDs','oldParentIDs','removedParentIDs','newParentIDs','sourceContactingParentChildSeparated','sourceParentDimensionIncreased')},'releaseReady':False}
 (P/'receipt.json').write_text(json.dumps(result,separators=(',',':')))
print('COMPLETE',tag,mode,result['summary'],flush=True)
