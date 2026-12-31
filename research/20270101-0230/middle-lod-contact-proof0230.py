"""Independent identity proof for neutral LOD: every original contact
triangle is retained unchanged, with the exact same raw neighbor
pair set (16 muscles,82 bones) and raw nonadjacent self pair set."""
from pathlib import Path
import json,gzip,numpy as np,hashlib,sys
from fractions import Fraction as Q
G=Path('../grid0230');P=Path('../grid1400/neighbor-raw1430');k='v59TrapMiddle';tag=sys.argv[1];z=np.load(G/(tag+'.npz'));F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);X=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);pa=z['retainedFaceIds'];A=z['sourceVertexIds'][z['faces']]
r=json.load(gzip.open(G/(tag+'-neutral-contact0230.json.gz'),'rt'));assert r['totals']['newPairs']==r['totals']['unresolved']==0 and r['totals']['oldPairs']==r['totals']['rawSourceContactPairs'];contact=np.unique([i for x in r['rows']for i in x['rawSourceContactFaceIds']]);idx=np.searchsorted(pa,contact);assert np.array_equal(pa[idx],contact)and np.array_equal(A[idx],F[contact])
rawpairs=np.fromfile(G/'middle-raw-self-pairs.u32','<u4').reshape(-1,2);cand=np.fromfile(G/'middle-lod-self-pairs.u32','<u4').reshape(-1,2);selfr=json.load(open(G/(tag+'-exact-self0230.json')));assert selfr['sourceSeparatedNewSelfPairs']==selfr['unresolved']==0
s=Path('research/pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
def tri(F,i):return [tuple(Q.from_float(float(v))for v in X[j])for j in F[i]]
rawset={tuple(sorted((int(i),int(j))))for i,j in rawpairs if classifyQ(tri(F,i),tri(F,j))[0] not in ['separated','degenerate']}
newset={tuple(sorted((int(pa[i]),int(pa[j]))))for i,j in cand if classifyQ(tri(A,i),tri(A,j))[0] not in ['separated','degenerate']}
assert rawset==newset
sfaces=np.unique(np.array(sorted(rawset),dtype=int).ravel());ii=np.searchsorted(pa,sfaces);sameSelfTriangles=bool(np.array_equal(pa[ii],sfaces) and np.array_equal(A[ii],F[sfaces]))
q=dict(scope=__doc__,candidate=tag,sha=hashlib.sha256((G/(tag+'.npz')).read_bytes()).hexdigest(),rawExternalPairs=r['totals']['rawSourceContactPairs'],retainedSameExternalPairs=r['totals']['oldPairs'],externalContactOriginalTriangles=len(contact),allExternalContactTrianglesCoordinateExact=True,sourceSelfPairs=len(rawset),retainedSameSelfPairs=len(newset),allSelfContactTrianglesCoordinateExact=sameSelfTriangles,releaseReady=False);(G/(tag+'-contact-proof0230.json')).write_text(json.dumps(q,indent=2));print(q)
