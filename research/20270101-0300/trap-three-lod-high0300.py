"""Simultaneous exact135° upper/middle/lower source-conforming display
LOD pair audit. Compare all intersecting original raw parent identities
with the same three authoritative ambient chart surfaces and measured
rig. Existing contacts are not certified as anatomically correct."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,sys
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
D=Path('../grid1400');G=Path('../grid0300');mid=sys.argv[1] if len(sys.argv)>1 else 'middle-lod-depth-chart135-0300';suffix='-d' if '-d135-' in mid else '';O=G/('trap-three-high'+suffix);O.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
spec=[('upper','trap','upper-contact-h3-bidirectional-b0130','upper-lod-depth-chart135-0300'),('middle','middle','middle-shoulder-gap-b0130-hybrid',mid),('lower','lower','lower-scapula-gap-a0200','lower-lod-depth-chart135-0300')]
data={}
for name,prefix,raw,lod in spec:
 for typ,tag in [('raw',raw),('lod',lod)]:
  P=D/(tag+'-part');r=json.load(open(P/'receipt.json'))
  def rd(fn,t,hs,dim=3):
   b=(P/(prefix+'-'+fn+'.bin')).read_bytes();assert H(b)==r[hs];return np.frombuffer(b,t).reshape(-1,dim)
  data[name,typ]=(P/(prefix+'-decoded.bin'),P/(prefix+'-faces.bin'),rd('decoded','<f8','decodedSHA'),rd('faces','<u4','facesSHA'),rd('parents','<u4','parentSHA',1).ravel())
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def group(a,b,mode):
 xp,xf,X,F,pa=data[a,mode];yp,yf,Y,J,pb=data[b,mode];p=O/f'{a}-{b}-{mode}-pairs.u32'
 r=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f641600',str(xp),str(xf),str(yp),str(yf),str(p)],text=True));q=np.fromfile(p,'<u4').reshape(-1,2);assert len(q)==r['exactCandidates'];out=set();un=0;cls=Counter()
 @lru_cache(None)
 def vx(i):return tuple(Q.from_float(float(k))for k in X[i])
 @lru_cache(None)
 def vy(i):return tuple(Q.from_float(float(k))for k in Y[i])
 for i,j in q:
  i,j=int(i),int(j);c,_=classifyQ([vx(int(k))for k in F[i]],[vy(int(k))for k in J[j]]);cls[c]+=1
  if c=='degenerate':un+=1
  elif c!='separated':out.add((int(pa[i]),int(pb[j])))
 return out,un,r,dict(cls)
rows=[]
for a,b in [('upper','middle'),('upper','lower'),('middle','lower')]:
 raw,un,r0,c0=group(a,b,'raw');lod,un1,r1,c1=group(a,b,'lod');row=dict(pair=[a,b],rawPairs=len(raw),lodPairs=len(lod),added=len(lod-raw),removed=len(raw-lod),unresolved=un+un1,rawBroad=r0,lodBroad=r1,rawClasses=c0,lodClasses=c1,addedIdentities=sorted(lod-raw),removedIdentities=sorted(raw-lod));rows.append(row);print({k:v for k,v in row.items()if not k.endswith('Identities')},flush=True)
q=dict(scope=__doc__,rows=rows,totalNew=sum(x['added']for x in rows),totalRemoved=sum(x['removed']for x in rows),unresolved=sum(x['unresolved']for x in rows),releaseReady=False);(G/('trap-three-lod-high'+suffix+'0300.json')).write_text(json.dumps(q,indent=2));print(q['totalNew'],q['totalRemoved'],q['unresolved'])
