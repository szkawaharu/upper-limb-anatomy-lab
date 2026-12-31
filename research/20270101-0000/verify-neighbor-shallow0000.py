"""Independent shallow target child-pair comparison. An improvement in
one witness does not remove an original parent pair. No adoption."""
from pathlib import Path
import numpy as np,json,sys,gzip,hashlib
from fractions import Fraction as Q
D=Path('../grid1400');G=Path('../grid0000');R=Path('/tmp/stock-neighbor0000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
base='direct-neighbor-postant-guard0000';tag='direct-neighbor-midant-shallow0000';target={tuple(x)for x in json.load(open(G/'neighbor-midant-guide0000.json'))['targets']}
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")])
sr=json.load(open(R/'receipt.json'));p=next(x for x in sr['poses']if x['angle']==134.5);q=next(x for x in sr['source']if x['id']=='v60DeltAnt')
def rd(p,t,k,dim=3):b=p.read_bytes();assert H(b)==k;return np.frombuffer(b,t).reshape(-1,dim)
A=rd(R/p['files']['v60DeltAnt']['name'],'<f4',p['files']['v60DeltAnt']['sha']).astype(float);AF=rd(R/'reference'/q['files']['faces']['name'],'<u4',q['files']['faces']['sha'])
def exact(t):return [tuple(Q.from_float(float(v))for v in x)for x in t]
rows=[]
for tag0 in [base,tag]:
 P=D/(tag0+'-parts');r=next(x for x in json.load(open(P/'receipt.json'))['rows']if x['id']=='v60DeltMid');V=rd(P/'v60DeltMid-decoded.bin','<f8',r['decodedSHA']);F=rd(P/'v60DeltMid-faces.bin','<u4',r['facesSHA']);pa=rd(P/'v60DeltMid-parents.bin','<u4',r['parentSHA'],1).ravel();pairs=np.fromfile(P/'v60DeltMid--v60DeltAnt-pairs.u32','<u4').reshape(-1,2);n=[]
 for i,j in pairs:
  key=(int(pa[i]),int(j))
  if key not in target:continue
  kind,_=classifyQ(exact(V[F[i]]),exact(A[AF[j]]))
  if kind=='separated':continue
  assert kind!='degenerate';gap,ax=sat(V[F[i]]/S,A[AF[j]]/S);n.append(dict(child=[int(i),int(j)],parent=list(key),kind=kind,gapMm=float(gap)))
 rows.append(dict(tag=tag0,exactContactingChildPairs=len(n),parentPairs=len({tuple(q['parent'])for q in n}),medianAbsGap=float(np.median(np.maximum(-np.array([q['gapMm']for q in n]),0))),witnesses=n))
out=dict(scope=__doc__,rows=rows,releaseReady=False);(G/'neighbor-shallow-target-proof0000.json').write_text(json.dumps(out,indent=2));print([{k:v for k,v in x.items()if k!='witnesses'}for x in rows])
