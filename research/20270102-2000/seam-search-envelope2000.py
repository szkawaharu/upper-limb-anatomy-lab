"""Exact conservative source occupancy for common patch: full padded
source space flood, not flood from truncated patch. Preserve all cells
that contain material or ambiguity. Empty-only cells are distinguished;
no tissue material bounds altered. Also screen full occupied cross-section
boundary continuity, which surface trace alone does not establish.
"""
from pathlib import Path
from fractions import Fraction as Q
from scipy.ndimage import binary_propagation,generate_binary_structure
import numpy as np,json,hashlib,itertools,sys,time
O=Path('../grid2000');P=Path('../grid1500/deltoid-raw');S=Path('../grid1830/serratus');h=Q(3,2);scale=Q(111,20000)
certName=sys.argv[1]if len(sys.argv)>1 else 'phase1-boundary-exact2000.json.gz'
import gzip
cert=json.loads(gzip.decompress((O/certName).read_bytes()));lo=tuple(map(Q,[66,264,24]));hi=tuple(map(Q,[108,300,96]));n=np.array([int((b-a)/h)+1 for a,b in zip(lo,hi)]);shape=tuple(n-1)
def canon(v):
 x,y,z=[Q(float(a))for a in v];return (-(x+14),Q(17,10)/scale+z-1341,y+72+Q(2,25)/scale)
H=lambda a:hashlib.sha256(a.tobytes()).hexdigest()
def grid(raw,F,name):
 # Canonical raw atlas rational coordinates. First compute closed integer
 # cell indices relative to patch lattice origin; pad full source domain.
 vmin=np.empty((len(raw),3),np.int32);vmax=vmin.copy()
 for i,v in enumerate(raw):
  for k,a in enumerate(canon(v)):
   t=(a-lo[k])/h;j=t//1;vmax[i,k]=int(j);vmin[i,k]=int(j)-(t.denominator==1)
 low=vmin[F].min(1);high=vmax[F].max(1)
 # all original closed surface edges incidence2, exact source material view.
 e=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,c=np.unique(e,axis=0,return_counts=True);assert np.all(c==2)
 origin=np.minimum(low.min(0)-2,[-2]*3);upper=np.maximum(high.max(0)+3,n+1);N=upper-origin;A=np.zeros(tuple(N+1),np.int32);L=low-origin;U=high-origin;assert (L>=0).all() and (U<N).all()
 for i in range(8):
  bits=np.array([(i>>k)&1 for k in range(3)]);z=np.where(bits,U+1,L);np.add.at(A,tuple(z.T),(-1)**int(bits.sum()))
 A=A.cumsum(0).cumsum(1).cumsum(2)[:-1,:-1,:-1];assert (A>=0).all();bd=A>0
 # Verify every triangle closed AABB all cells covered, summed-area test.
 B=np.pad(bd.astype(np.int64),((1,0),(1,0),(1,0))).cumsum(0).cumsum(1).cumsum(2);cnt=np.zeros(len(F),np.int64)
 for i in range(8):
  bits=np.array([(i>>k)&1 for k in range(3)]);z=np.where(bits,U+1,L);cnt+=(-1)**(3-int(bits.sum()))*B[tuple(z.T)]
 assert np.array_equal(cnt,np.prod(U-L+1,axis=1))
 outer=np.zeros(tuple(N),bool)
 for k in range(3):
  q=[slice(None)]*3;q[k]=0;outer[tuple(q)]=True;q[k]=-1;outer[tuple(q)]=True
 ext=binary_propagation(outer&~bd,structure=generate_binary_structure(3,1),mask=~bd)
 keep=~ext
 sl=tuple(slice(int(-origin[k]),int(-origin[k]+n[k]-1))for k in range(3));m=keep[sl].copy();b=bd[sl].copy()
 assert m.shape==shape
 res=dict(name=name,sourceFaces=len(F),sourceVertices=len(raw),rawSHA=H(raw),facesSHA=H(F),fullCells=int(np.prod(N)),fullBoundary=int(bd.sum()),fullProvenExterior=int(ext.sum()),fullOriginalClosedEdgeIncidence2=True,fullSourceAllClosedAABBMarked=True,patchRetained=int(m.sum()),patchSurfaceAABB=int(b.sum()),patchMaterialMaskSHA=H(m))
 print(res,flush=True);return m,b,res

# Whole source occupancy retained inside a common search envelope. Every
# candidate crop is aligned to the globally evaluated 1.5mm lattice.
parts=[]
for k in ['v60DeltMid','v60DeltPost','v58Serratus']:
 if k=='v58Serratus':raw=np.fromfile(S/'rawAtlas.bin','<f8').reshape(-1,3);F=np.fromfile(S/'faces.bin','<u4').reshape(-1,3)
 else:raw=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3)
 parts.append(grid(raw,F,k))
MD=parts[0][0]|parts[1][0];MS=parts[2][0]
np.savez_compressed(O/'seam-search-envelope2000.npz',lo=list(map(float,lo)),hi=list(map(float,hi)),h=float(h),post=parts[1][0],mid=parts[0][0],serratus=MS)
(O/'seam-search-envelope2000.json').write_text(json.dumps(dict(scope=__doc__,lo=list(map(float,lo)),hi=list(map(float,hi)),parts=[x[2]for x in parts],releaseReady=False),indent=2)+'\n')
