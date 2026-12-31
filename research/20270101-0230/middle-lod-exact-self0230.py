"""Exact self-contact diagnostic for neutral retained-source LOD.
Compare candidate revised faces to original source parent identities.
No dynamic or release claim."""
from pathlib import Path
import numpy as np,json,hashlib,subprocess,sys
from fractions import Fraction as Q
from collections import Counter
G=Path('../grid0230');P=Path('../grid1400/neighbor-raw1430');k='v59TrapMiddle';tag=sys.argv[1];z=np.load(G/(tag+'.npz'));V=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);ids=z['sourceVertexIds'];B=z['faces'];pa=z['retainedFaceIds'];H=lambda b:hashlib.sha256(b).hexdigest()
A=V[ids];va=G/'middle-lod-self-positions.f64';fa=G/'middle-lod-self-faces.u32';pair=G/'middle-lod-self-pairs.u32';A.tofile(va);B.tofile(fa)
r=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f641600',str(va),str(fa),'self',str(pair)],text=True));p=np.fromfile(pair,'<u4').reshape(-1,2);assert len(p)==r['exactCandidates'];s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def triangle(A,idx):return [tuple(Q.from_float(float(v))for v in A[i])for i in idx]
new=[];old=[];un=[];classes=Counter()
for i,j in p:
 i,j=int(i),int(j);kind,_=classifyQ(triangle(A,B[i]),triangle(A,B[j]));classes[kind]+=1
 if kind=='separated':continue
 if kind=='degenerate':un.append([i,j]);continue
 a,b=int(pa[i]),int(pa[j]);source,_=classifyQ(triangle(V,F[a]),triangle(V,F[b]))
 w=dict(childFaces=[i,j],sourceParentFaces=[a,b],childKind=kind,originalKind=source)
 if source=='separated':new.append(w)
 elif source=='degenerate':un.append(w)
 else:old.append(w)
q=dict(scope=__doc__,candidateSHA=H((G/(tag+'.npz')).read_bytes()),broad=r,classes=dict(classes),sourceSeparatedNewSelfPairs=len(new),oldPairs=len(old),unresolved=len(un),newWitnesses=new[:80],releaseReady=False);(G/(tag+'-exact-self0230.json')).write_text(json.dumps(q,indent=2));print({k:v for k,v in q.items()if k!='newWitnesses'})
