"""Compare immutable historical upper chart source with original exact
raw atlas material geometry at neutral. This is a surface-distance
sample, not an owner mapping or new attachment permission."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util
D=Path('../grid1400/trap');G=Path('../grid0230');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
X=np.fromfile(D/'trap-rest-mm.f64','<f8').reshape(-1,3);F=np.fromfile(D/'trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(D/'trap-owner.u8','u1');r=json.load(open(D/'trap-compare-manifest.json'));assert H(X.tobytes())==r['sourceRestSHA']and H(F.tobytes())==r['facesSHA']and H(C.tobytes())==r['classesSHA']
V=np.fromfile(G/'raw-neighbors/v59TrapUpper.f64','<f8').reshape(-1,3);J=np.fromfile(G/'raw-neighbors/v59TrapUpper.u32','<u4').reshape(-1,3);Y=np.c_[-(V[:,0]+14),1.7/S+V[:,2]-1341,V[:,1]+72+.08/S]
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def sample(V,F):
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.vstack([V,V[E].mean(1),V[F].mean(1)])
Q=sample(X,F);Q1=sample(Y,J)
with nd.Mesh(Y,J)as m:d,_,_,f,_=m.query(Q,threads=4)
with nd.Mesh(X,F)as m:d1,_,_,f1,_=m.query(Q1,threads=4)
s=lambda d,f:dict(samples=len(d),maxAbsMm=float(abs(d).max()),p95AbsMm=float(np.quantile(abs(d),.95)),nonzeroAmbiguous=int(((f!=0)&(abs(d)>1e-6)).sum()))
q=dict(scope=__doc__,historicalFaces=len(F),historicalVertices=len(X),historicalOwnerVertices=int((C!=0).sum()),atlasFaces=len(J),atlasVertices=len(Y),historicalToAtlas=s(d,f),atlasToHistorical=s(d1,f1),releaseReady=False);(G/'upper-historical-source-witness0230.json').write_text(json.dumps(q,indent=2));print(q)
