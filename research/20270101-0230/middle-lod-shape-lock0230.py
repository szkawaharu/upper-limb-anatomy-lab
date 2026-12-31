"""Protect source neighborhoods with substantial original-to-LOD
surface distance. Separate display approximation, preserve owners."""
from pathlib import Path
import numpy as np,json,sys,importlib.util
from scipy.spatial import cKDTree
G=Path('../grid0230');P=Path('../grid1400/neighbor-raw1430');k='v59TrapMiddle';X=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);tag=sys.argv[1];z=np.load(G/(tag+'.npz'));A=X[z['sourceVertexIds']];B=z['faces']
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def sample(V,F):
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.vstack([V,V[E].mean(1),V[F].mean(1)])
a=sample(X,F);b=sample(A,B)
with nd.Mesh(A,B)as m:d,_,_,_,_=m.query(a,threads=4)
with nd.Mesh(X,F)as m:d2,_,_,_,_=m.query(b,threads=4)
thr=.60;focus=np.vstack([a[abs(d)>thr],b[abs(d2)>thr]]);tree=cKDTree(X);near={i for ll in tree.query_ball_point(focus,1.5)for i in ll};old=set(json.load(open(sys.argv[2]))['sourceVertices']);allv=old|near;r=dict(scope=__doc__,sourceVertices=sorted(allv),oldLocks=len(old),newLocks=len(allv-old),focus=len(focus),thresholdMm=thr,radiusMm=1.5,lockedVertices=len(allv),releaseReady=False);(G/(sys.argv[3]+'.json')).write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items()if k!='sourceVertices'})
