"""Simultaneous neutral display-LOD pair audit of all three trapezius
parts in one common canonical mm frame. Prior raw material fixed;
upper uses actual historical source + its exact owners (not substituted
atlas). All raw contact identities must remain, no new cross pairs."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,gzip
from fractions import Fraction as Q
from collections import Counter
from functools import lru_cache
G=Path('../grid0300');D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;C=G/'trap-three-neutral-depth2';C.mkdir(exist_ok=True)
def canonical(v):return np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S]
specs=[('upper','upper-lod-depth2-0300',D/'trap/trap-rest-mm.f64',D/'trap/trap-faces.u32',False),('middle','middle-lod-depth2-0300',D/'neighbor-raw1430/v59TrapMiddle-rawAtlas.bin',D/'neighbor-raw1430/v59TrapMiddle-faces.bin',True),('lower','lower-lod-depth2-0300',Path('../grid0200/lower-raw/v59TrapLower-rawAtlas.bin'),Path('../grid0200/lower-raw/v59TrapLower-faces.bin'),True)]
data={}
for name,tag,x,f,atlas in specs:
 X=np.fromfile(x,'<f8').reshape(-1,3);F=np.fromfile(f,'<u4').reshape(-1,3);X=canonical(X)if atlas else X;z=np.load(G/(tag+'.npz'));V=X[z['sourceVertexIds']];B=z['faces'];pa=z['retainedFaceIds'];assert np.array_equal(np.unique(pa),pa)
 for mode,a,b in [('raw',X,F),('lod',V,B)]:
  a.astype('<f8').tofile(C/f'{name}-{mode}.f64');b.astype('<u4').tofile(C/f'{name}-{mode}.u32')
 data[name]=(X,F,V,B,pa)
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def group(a,b,mode):
 i=0 if mode=='raw'else 2;X,F=data[a][i:i+2];Y,J=data[b][i:i+2];pa=np.arange(len(F))if mode=='raw'else data[a][4];pb=np.arange(len(J))if mode=='raw'else data[b][4];p=C/f'{a}-{b}-{mode}-pairs.u32'
 r=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f641600',str(C/f'{a}-{mode}.f64'),str(C/f'{a}-{mode}.u32'),str(C/f'{b}-{mode}.f64'),str(C/f'{b}-{mode}.u32'),str(p)],text=True));q=np.fromfile(p,'<u4').reshape(-1,2);assert len(q)==r['exactCandidates'];new=set();un=0;cls=Counter()
 @lru_cache(None)
 def vx(i):return tuple(Q.from_float(float(k))for k in X[i])
 @lru_cache(None)
 def vy(i):return tuple(Q.from_float(float(k))for k in Y[i])
 for i,j in q:
  i,j=int(i),int(j);c,_=classifyQ([vx(int(k))for k in F[i]],[vy(int(k))for k in J[j]]);cls[c]+=1
  if c=='degenerate':un+=1
  elif c!='separated':new.add((int(pa[i]),int(pb[j])))
 return new,un,r,dict(cls)
rows=[]
for a,b in [('upper','middle'),('upper','lower'),('middle','lower')]:
 raw,un,r0,c0=group(a,b,'raw');lod,un1,r1,c1=group(a,b,'lod');row=dict(pair=[a,b],rawPairs=len(raw),lodPairs=len(lod),added=len(lod-raw),removed=len(raw-lod),unresolved=un+un1,rawBroad=r0,lodBroad=r1,rawClasses=c0,lodClasses=c1,addedIdentities=sorted(lod-raw),removedIdentities=sorted(raw-lod));rows.append(row);print({k:v for k,v in row.items()if not k.endswith('Identities')},flush=True)
q=dict(scope=__doc__,rows=rows,totalNew=sum(x['added']for x in rows),totalRemoved=sum(x['removed']for x in rows),unresolved=sum(x['unresolved']for x in rows),releaseReady=False);(G/'trap-three-lod-neutral-depth2-0300.json').write_text(json.dumps(q,indent=2));print(q['totalNew'],q['totalRemoved'],q['unresolved'])
