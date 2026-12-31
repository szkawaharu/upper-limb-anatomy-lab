"""Conservative exact source-material grid support.
Every closed source triangle's exact rational AABB marks every overlapping
closed grid cell. A 6-face-connected chain of unmarked cells from a padded
box boundary cannot cross any source surface. Only those proven exterior
cells are omitted. Enclosed voids and all ambiguous boundary cells are
retained, so actual material is never excluded. No visual/contact claim."""
import numpy as np
from fractions import Fraction as Q
from scipy.ndimage import binary_propagation,generate_binary_structure
import hashlib,json
H=lambda b:hashlib.sha256(b).hexdigest()
def occupancy(X0,F,lo,n,h):
 n=np.asarray(n,int);shape=tuple(n-1);loq=tuple(Q.from_float(float(x))for x in lo);hq=Q.from_float(float(h));scale=Q(111,20000)
 # exact closed-cell lower/upper indices for source coordinates, including
 # both adjacent cells for vertices exactly on a coordinate plane.
 vl=np.empty((len(X0),3),int);vh=vl.copy()
 for i,x in enumerate(X0):
  for k,v in enumerate(x):
   t=(Q.from_float(float(v))/scale-loq[k])/hq;j=t//1;vh[i,k]=int(j);vl[i,k]=int(j)-(t.denominator==1)
 assert (vl>=0).all()and(vh<n-1).all()
 low=vl[F].min(1);high=vh[F].max(1)
 # 3D difference array marking every closed AABB at integer grid resolution.
 A=np.zeros(tuple(n),np.int32)
 for i in range(8):
  bits=np.array([(i>>k)&1 for k in range(3)]);z=np.where(bits,high+1,low);np.add.at(A,tuple(z.T),(-1)**int(bits.sum()))
 A=A.cumsum(0).cumsum(1).cumsum(2)[:-1,:-1,:-1];assert (A>=0).all();boundary=A>0
 # Verify every source triangle's full discrete range again independently:
 # all AABB cells individually marked via summed-area table counts.
 B=np.pad(boundary.astype(np.int64),((1,0),(1,0),(1,0))).cumsum(0).cumsum(1).cumsum(2);cnt=np.zeros(len(F),np.int64)
 for i in range(8):
  bits=np.array([(i>>k)&1 for k in range(3)]);z=np.where(bits,high+1,low);cnt+=(-1)**(3-int(bits.sum()))*B[tuple(z.T)]
 assert np.array_equal(cnt,np.prod(high-low+1,axis=1))
 outer=np.zeros(shape,bool)
 for k in range(3):
  s=[slice(None)]*3;s[k]=0;outer[tuple(s)]=True;s[k]=-1;outer[tuple(s)]=True
 ext=binary_propagation(outer&~boundary,structure=generate_binary_structure(3,1),mask=~boundary)
 retained=~ext;assert (retained|ext).all()and not (boundary&ext).any()
 # Source topology proof: every original undirected source edge has incidence 2.
 e=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,c=np.unique(e,axis=0,return_counts=True);assert np.all(c==2)
 q={'scope':__doc__,'cells':int(np.prod(shape)),'surfaceAABBCells':int(boundary.sum()),'retainedMaterialOrAmbiguousCells':int(retained.sum()),'provenExteriorCells':int(ext.sum()),'originalClosedEdgeIncidence2':True,'sourceAABBAllCovered':True,'sourceVertices':len(X0),'sourceFaces':len(F),'retainedSHA':H(retained.tobytes()),'boundarySHA':H(boundary.tobytes()),'sourceFaceSHA':H(F.astype('<u4').tobytes()),'sourcePositionSHA':H(X0.tobytes()),'releaseReady':False}
 return retained,boundary,q
