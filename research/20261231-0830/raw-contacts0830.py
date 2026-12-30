"""Independent exact F32 triangle contact of all three raw deltoids against
all 17 muscles and 82 bones, same-body source rest and posed buffers.
Baseline groupLift pair IDs retained. Source-separated and new pose IDs
counted explicitly; not a continuous collision or local volume proof."""
from pathlib import Path
import numpy as np,subprocess,json,sys,itertools,hashlib
from fractions import Fraction as Q
from scipy.spatial.transform import Rotation as R
D=Path('work0330');S=.00555;P=Path('/tmp/gh-composite-stock0830');O=Path('work0830/results/lift');B=Path('work0700/results/shoulder-rig-bones');T=Path('work0800/results/gh-torso');tag=sys.argv[1]
OUT=O/('contacts-'+tag);OUT.mkdir(exist_ok=True);out=[]
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);cl=ns['classifyQ']
rec=json.load(open(P/'receipt.json'));assert rec['allPassed'];bones=json.load(open('work0830/results/composite-input0830.json'))['rows'][0]['bones'];raw=['v60DeltAnt','v60DeltMid','v60DeltPost'];parts={}
def data(k,s,f,p,bone=False):
 X=np.fromfile(s,'<f4').reshape(-1,3);F=np.fromfile(f,'<u4').reshape(-1,3);V=np.fromfile(p,'<f4').reshape(-1,3);assert X.shape==V.shape
 parts[k]={'X':X,'F':F,'V':V,'f':f,'p':p,'lo':V.min(0),'hi':V.max(0),'bone':bone}
for r in rec['source']:
 k=r['id']
 if k in raw:data(k,O/f'{k}-rest.f32',O/f'{k}-faces.u32',O/f'{k}-{tag}.f32')
 else:data(k,P/'reference'/f'{k}-rest.bin',P/'reference'/f'{k}-faces.bin',P/f'{k}-p90-a135-ax0-compositeSelected.f32')
for k,q in bones.items():
 f=B/f'{k}-faces.u32';s=B/f'{k}-rest.f32';X=np.fromfile(s,'<f4').reshape(-1,3);V=(R.from_quat(q['q']).apply(X.astype(float)-q['rest'])+q['p']).astype('<f4');p=OUT/f'{k}.f32';V.tofile(p);data(k,s,f,p,True)
import re
man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',(D/'repo/index.html').read_text()).group(1))
for r in man:
 k=r['id'];f=T/f'{k}.u32';s=T/f'{k}.f32';data(k,s,f,s,True)
assert len(parts)==99, len(parts)
pairs=[(k,l)for k in raw for l in parts if l not in raw or raw.index(l)>=raw.index(k)]
base={}
if tag!='groupLift':
 doc=json.load(open(O/'contacts-groupLift'/'receipt.json'));assert doc['complete'];base={tuple(q['pair']):{(i,j):ty for i,j,st,ty in q['hits']}for q in doc['rows']}
rank={'point':0,'segment':1,'area':2}
def exact(v):return [tuple(Q.from_float(float(t))for t in x)for x in v]
def qtri(V,F,i):return exact(V[F[i]])
for k,l in pairs:
 a,b=parts[k],parts[l]
 if np.any(a['hi']<b['lo'])or np.any(b['hi']<a['lo']):
  continue
 tmp=OUT/'tmp.u32'
 args=[str(D/'strict-broad0330'),str(a['p']),str(a['f'])]+(['self',str(tmp)]if k==l else [str(b['p']),str(b['f']),str(tmp)])
 subprocess.check_output(args,text=True);cand=np.fromfile(tmp,'<u4').reshape(-1,2)
 hits=[];bad=0;unresolved=0;new=0;greater=0;baseIds=base.get((k,l),{})
 # exact binary32 arithmetic for each candidate.
 for i,j in cand:
  i,j=int(i),int(j);ty,_=cl(qtri(a['V'],a['F'],i),qtri(b['V'],b['F'],j))
  if ty=='separated':continue
  if ty=='degenerate':unresolved+=1;continue
  st,_=cl(qtri(a['X'],a['F'],i),qtri(b['X'],b['F'],j))
  hits.append([i,j,st,ty]);bad+=st=='separated'
  if tag!='groupLift':
   old=baseIds.get((i,j))
   if old is None:new+=1
   elif rank.get(ty,99)>rank.get(old,99):greater+=1
 if hits or unresolved:
  row={'pair':[k,l],'bone':b['bone'],'broadCount':len(cand),'hits':hits,'sourceSeparated':bad,'unresolved':unresolved,'newFromLift':new,'increasedDimension':greater}
  out.append(row);print(k,l,len(hits),'sourceSeparated',bad,'new',new,'greater',greater,'unknown',unresolved,flush=True)
 (OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'rows':out,'complete':False},separators=(',',':')))
(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'rows':out,'complete':True,'pairCount':len(pairs),'allBodies':len(parts),'releaseReady':False},separators=(',',':')))
for t in [True,False]:
 rows=[q for q in out if q['bone']==t];print('SUM',tag,'bone',t,'hits',sum(len(q['hits'])for q in rows),'source sep',sum(q['sourceSeparated']for q in rows),'new',sum(q['newFromLift']for q in rows),'greater',sum(q['increasedDimension']for q in rows),'unresolved',sum(q['unresolved']for q in rows),flush=True)
