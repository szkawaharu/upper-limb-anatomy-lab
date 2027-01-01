"""Exact independent same-body LAT artificial stage encoded self-contact audit.
All original LAT parents, exact rational source partition child comparisons.
Adjacent shared-index faces excluded; no actual bone/muscle/device claim."""
from pathlib import Path
import numpy as np,json,hashlib,sys,subprocess
from fractions import Fraction as Q
from functools import lru_cache
H=lambda p:hashlib.sha256(p.read_bytes()).hexdigest();S=Q(111,20000);C=Path('../grid0900/full-h3-part');P=Path('/tmp/native-lat-field0200');D=Path(sys.argv[1]);r=json.load(open(D/'receipt.json'));assert r['sourceGroups']==list(range(9)) and not r['actualPose'] and not r['edgeViolations'] and not r['areaViolations'] and not r['roundedDegenerate'] and r['ownerFloat32Exact']
part=json.load(open('research/20270101-0900/full-h3-source-partition0900.json'));assert H(C/'cut-coords.txt')==part['files']['cut-coords.txt']
def rd(n,dt,sha,dim):
 p=D/(n+'.bin');assert H(p)==r[sha];return np.fromfile(p,dt).reshape(-1,dim)
Y=rd('decoded','<f8','decodedSHA',3);F=rd('faces','<u4','facesSHA',3);pa=rd('parents','<u4','globalParentsSHA',1).ravel();X=np.fromfile(P/'sourceFloat32.bin','<f4').reshape(-1,3);F0=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);N=len(X);assert H(P/'sourceFloat32.bin')==part['sourceSHA'] and H(P/'faces.bin')==part['sourceFacesSHA']
coords=(C/'cut-coords.txt').read_bytes().splitlines();assert len(coords)+N==len(Y)
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
@lru_cache(None)
def sy(i):return tuple(Q.from_float(float(x))for x in Y[i])
@lru_cache(None)
def sx(i):return tuple(Q.from_float(float(x))/S for x in X[i])if i<N else tuple(Q(x.decode())for x in coords[i-N].split())
@lru_cache(None)
def parent(i,j):return classifyQ([sx(int(x))for x in F0[i]],[sx(int(x))for x in F0[j]])[0]
out=D/'self-exact-broad.u32';broad=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f640900',str(D/'decoded.bin'),str(D/'faces.bin'),'self',str(out)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==broad['exactCandidates']
newChild=[];newParent=set();unresolved=contacts=sourceExisting=0
for i,j in pairs:
 i,j=int(i),int(j);a,k=classifyQ([sy(int(x))for x in F[i]],[sy(int(x))for x in F[j]])
 if a=='separated':continue
 if a=='degenerate':unresolved+=1;continue
 contacts+=1;b,_=classifyQ([sx(int(x))for x in F[i]],[sx(int(x))for x in F[j]])
 if b=='degenerate':unresolved+=1
 elif b=='separated':newChild.append((i,j))
 else:sourceExisting+=1
 p,q=sorted((int(pa[i]),int(pa[j])));k=parent(p,q)
 if k=='separated':newParent.add((p,q))
 if k=='degenerate':unresolved+=1
z=dict(scope=__doc__,fieldSHA=r['fieldSHA'],mode=r['mode'],numericalFraction=r['numericalFraction'],actualPose=False,decodedSHA=r['decodedSHA'],facesSHA=r['facesSHA'],broad=broad,actualContactChildren=contacts,sourceExistingChildren=sourceExisting,newSourceSeparatedChildren=len(newChild),newSourceSeparatedParents=len(newParent),unresolved=unresolved,childExamples=newChild[:25],parentExamples=sorted(newParent)[:25],releaseReady=False)
(D/'self-exact-0900.json').write_text(json.dumps(z,indent=2));print(z,flush=True)
