"""Recheck all stored Float64 ambient lattice tetrahedral orientations
using an explicit signed determinant polynomial and conservative
absolute floating-point error bound. Exact stationary boundary. Sampled
source triangle mesh is not yet conformingly clipped; no contact/release
claim. Positive sign plus fixed boundary gives degree-one common map
for this continuous PL volume, separate from rendered triangulation."""
from pathlib import Path
import numpy as np,json,hashlib,itertools,sys
D=Path('../../work1130/results');p=D/sys.argv[1];q=np.load(p);W=q['mapped'];n=q['sourceShape'];h=float(q['step']);lo=q['origin'];assert h==8.0;eps=np.finfo(float).eps
B=np.zeros(tuple(n),bool);B[[0,-1],:,:]=True;B[:,[0,-1],:]=True;B[:,:,[0,-1]]=True;ii=np.stack(np.where(B),axis=1);assert np.array_equal(W[B],lo+ii*h)
base=W[:-1,:-1,:-1].reshape(-1,3);Mnode=float(np.abs(W).max());rows=[]
# Difference of two stored doubles then divide by exact power of 2.
# For normal finite coordinates, worst-case absolute entry error <=
# 4 eps Mnode/h (padding for subtraction and scale). Each determinant
# term product perturbation <= 3 E (M+E)^2; six terms plus floating
# arithmetic gamma bound for products and additions.
entryErr=4*eps*Mnode/h
for perm in itertools.permutations(range(3)):
 v1=np.zeros(3,int);v1[perm[0]]=1;v2=v1.copy();v2[perm[1]]=1;v3=np.ones(3,int)
 def block(k):return W[k[0]:k[0]+n[0]-1,k[1]:k[1]+n[1]-1,k[2]:k[2]+n[2]-1].reshape(-1,3)
 A=np.stack([(block(k)-base)/h for k in [v1,v2,v3]],axis=2);B=np.stack([v1,v2,v3],axis=1);sign=int(round(np.linalg.det(B)));a,b,c=A[:,0],A[:,1],A[:,2];det=sign*(a[:,0]*b[:,1]*c[:,2]+a[:,1]*b[:,2]*c[:,0]+a[:,2]*b[:,0]*c[:,1]-a[:,2]*b[:,1]*c[:,0]-a[:,1]*b[:,0]*c[:,2]-a[:,0]*b[:,2]*c[:,1]);M=float(abs(A).max());bound=18*entryErr*(M+entryErr)**2 + 100*eps*6*(M+entryErr)**3
 row={'permutation':list(perm),'tetCount':len(det),'detMinimum':float(det.min()),'detMaximum':float(det.max()),'roundoffBound':bound,'certifiedLower':float(det.min()-bound),'nonpositiveOrUncertain':int((det<=bound).sum())};rows.append(row);print(row,flush=True)
(D/'neutral-pl-certificate1130.json').write_text(json.dumps({'scope':__doc__,'gridSHA':hashlib.sha256(p.read_bytes()).hexdigest(),'mappedArraySHA':hashlib.sha256(W.tobytes()).hexdigest(),'boundaryExact':True,'tetCount':sum(r['tetCount']for r in rows),'allPositive':all(r['certifiedLower']>0 for r in rows),'rows':rows,'releaseReady':False},indent=2))
