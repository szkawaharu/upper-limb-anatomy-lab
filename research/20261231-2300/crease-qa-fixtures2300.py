"""Synthetic crease QA fixture: two child triangles of one flat original
parent can preserve edge lengths/areas while a seam appears. Verify the
analytic cosine derivative independently by finite difference.
No anatomical model or release inference."""
import numpy as np,json
from pathlib import Path
from scipy.spatial.transform import Rotation
X=np.array([[0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[.2,-.8,0.]])
F=np.array([[0,1,2],[1,0,3]]) # consistent front normals, common edge 0-1
def nrm(T):
 u=T[1]-T[0];v=T[2]-T[0];n=np.cross(u,v);return u,v,n/np.linalg.norm(n),np.linalg.norm(n)
def cosine(Y):return float(nrm(Y[F[0]])[2]@nrm(Y[F[1]])[2])
def edge_area(Y):
 T=Y[F];return np.linalg.norm(T-T[:,[1,2,0]],axis=2),np.linalg.norm(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]),axis=1)
def gradient(Y):
 T0,T1=Y[F];n0=nrm(T0)[2];n1=nrm(T1)[2];G=np.zeros_like(Y)
 def grad(T,other):
  u,v,n,l=nrm(T);g=(other-(n@other)*n)/l;gb=np.cross(v,g);gc=np.cross(g,u);return np.array([-gb-gc,gb,gc])
 np.add.at(G,F[0],grad(T0,n1));np.add.at(G,F[1],grad(T1,n0));return G
Y=X.copy();Y[3]=Rotation.from_rotvec([np.pi/3,0,0]).apply(Y[3]);edges0,ar0=edge_area(X);edges1,ar1=edge_area(Y)
assert np.max(np.abs(edges1/edges0-1))<1e-13 and np.max(np.abs(ar1/ar0-1))<1e-13
src=float(np.rad2deg(np.arccos(np.clip(cosine(X),-1,1))));dst=float(np.rad2deg(np.arccos(np.clip(cosine(Y),-1,1))));assert src<1e-6 and abs(dst-60)<1e-12
g=gradient(Y);rng=np.random.default_rng(23);errors=[]
for i in range(16):
 d=rng.normal(size=Y.shape);d/=np.linalg.norm(d);h=1e-6;fd=(cosine(Y+h*d)-cosine(Y-h*d))/(2*h);analytic=float(np.sum(g*d));errors.append(abs(fd-analytic))
assert max(errors)<1e-8
# Positive gradient perturbation reduces this seam locally.
U=Y+1e-4*g;assert cosine(U)>cosine(Y)
q=dict(scope=__doc__,sourceAngleDeg=src,foldedAngleDeg=dst,edgeRatios=(edges1/edges0).tolist(),sourceEdges=edges0.tolist(),areaRatio=(ar1/ar0).tolist(),maxDirectionalDerivativeError=max(errors),analyticAscentDecreasesCrease=bool(cosine(U)>cosine(Y)),releaseReady=False)
Path('research/20261231-2300/crease-qa-fixtures2300.json').write_text(json.dumps(q,indent=2));print(q)
