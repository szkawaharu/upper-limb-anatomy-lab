"""Exact F32 dyadic source/posed triangle contacts for main visible flap
muscle groups (three deltoids, upper trapezius, latissimus) vs all 17 source
muscles at one fixed actual rig pose. No continuous or release claim."""
from pathlib import Path
from fractions import Fraction as Q
from collections import Counter
import numpy as np,json,hashlib,subprocess,sys,itertools
D=Path('work0330');R=Path('/tmp/gh-rest-stock0800');O=Path('work0800/results');plane=int(sys.argv[1]);a=int(sys.argv[2]);ax=int(sys.argv[3]);tag=sys.argv[4];P=O/f'gh-rest-muscle-contact-{plane}-{a}-{ax}-{tag}';P.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
keys=[p['id']for p in json.load(open(R/'receipt.json'))['source']];assert len(keys)==17
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
parts={}
for k in keys:
 G=R/'reference'/f'{k}-faces.bin';X=R/'reference'/f'{k}-rest.bin';V=R/f'{k}-p{plane}-a{a}-ax{ax}-{tag}.f32';f=np.fromfile(G,'<u4').reshape(-1,3);x=np.fromfile(X,'<f4').reshape(-1,3);v=np.fromfile(V,'<f4').reshape(-1,3)
 def xq(z):return tuple(Q.from_float(float(t))for t in z)
 parts[k]={'G':G,'V':V,'F':f,'Xq':[xq(z)for z in x],'Vq':[xq(z)for z in v],'lo':v.min(0),'hi':v.max(0)}
targets={'v59TrapUpper','v59Lat','v60DeltAnt','v60DeltMid','v60DeltPost'};rows=[]
for k,l in itertools.combinations_with_replacement(keys,2):
 if k not in targets and l not in targets:continue
 p,q=parts[k],parts[l];out=P/'tmp.u32';args=[str(D/'strict-broad0330'),str(p['V']),str(p['G'])]
 if np.any(p['hi']<q['lo'])or np.any(q['hi']<p['lo']):continue
 if p is q:args+=['self',str(out)]
 else:args+=[str(q['V']),str(q['G']),str(out)]
 broad=json.loads(subprocess.check_output(args,text=True));z=np.fromfile(out,'<u4').reshape(-1,2);assert len(z)==broad['exactCandidates'];hits=[];counts=Counter()
 for i,j in z:
  i,j=int(i),int(j);f=p['F'][i];g=q['F'][j];ty,_=classifyQ([p['Vq'][v]for v in f],[q['Vq'][v]for v in g]);counts['act-'+ty]+=1
  if ty=='separated':continue
  st,_=classifyQ([p['Xq'][v]for v in f],[q['Xq'][v]for v in g]);counts['src-'+st]+=1;hits.append([i,j,st,ty])
 row={'pair':[k,l],'positionsSHA':[H(p['V'].read_bytes()),H(q['V'].read_bytes())],'counts':dict(counts),'actualHits':hits,'sourceSeparated':sum(v[2]=='separated'for v in hits)};rows.append(row);print(tag,a,k,l,len(hits),row['sourceSeparated'],flush=True)
 (P/'receipt.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'angle':a,'plane':plane,'axial':ax,'rows':rows,'releaseReady':False},separators=(',',':')))
print('COMPLETE',tag,a,len(rows),sum(r['sourceSeparated']for r in rows),flush=True)
