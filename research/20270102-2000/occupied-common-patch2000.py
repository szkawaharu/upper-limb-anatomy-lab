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
cert=json.loads(gzip.decompress((O/certName).read_bytes()));lo=tuple(Q(v)for v in cert['lo']);hi=tuple(Q(v)for v in cert['hi']);n=np.array(cert['n']);shape=tuple(n-1)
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
parts=[]
for k in ['v60DeltMid','v60DeltPost','v58Serratus']:
 if k=='v58Serratus':raw=np.fromfile(S/'rawAtlas.bin','<f8').reshape(-1,3);F=np.fromfile(S/'faces.bin','<u4').reshape(-1,3)
 else:raw=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3)
 parts.append(grid(raw,F,k))
mD=parts[0][0]|parts[1][0];mS=parts[2][0];mat=mD|mS
# Full occupied crossing-face continuity: include four corners of every
# retained cell incident to each patch face. This conservative condition
# guarantees equality of old and new nested P1 maps on that occupied face.
def face_nodes(mask):
 ids=set()
 for ax in range(3):
  qq=[k for k in range(3)if k!=ax]
  for side in [0,n[ax]-1]:
   sl=[slice(None)]*3;sl[ax]=0 if side==0 else -1
   for u,v in np.argwhere(mask[tuple(sl)]):
    for a,b in itertools.product([0,1],repeat=2):
     z=np.zeros(3,int);z[ax]=side;z[qq]=[u+a,v+b];ids.add(int(np.ravel_multi_index(tuple(z),tuple(n))))
 return sorted(ids)
bdD=face_nodes(mD);bdS=face_nodes(mS);node=np.indices(tuple(n)).reshape(3,-1).T*float(h)+np.array(lo,float);overlap=np.intersect1d(bdD,bdS)
# Old original fields; exact source region aligned/nested by construction.
def evalz(z,x):
 j,w=weights(x,z['lo'],z['n'],float(z['step']));return np.einsum('ij,ijk->ik',w,z['field'][j])
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
d=np.load('../grid1900/deltoid-fresh1351900.npz');c=np.load('../grid1900/serratus-fresh1351900-h12.npz')
Yd=evalz(d,node[bdD]);Ys=evalz(c,node[bdS]);mismatch=np.linalg.norm(evalz(d,node[overlap])-evalz(c,node[overlap]),axis=1) if len(overlap) else np.empty(0)
# True original owner constraints and exact trace basis remain; compare
# occupied boundary positions to already uniquely fixed source points.
forms={int(i):({int(j):Q(v)for j,v in a},[Q(v)for v in y])for i,a,y in cert['forms']};oldFixed={i:y for i,(a,y)in forms.items()if not a}
def conflicts(ids,values):
 sel=[k for k,i in enumerate(ids)if i in oldFixed];return int(np.sum(np.linalg.norm(values[sel]-np.array([[float(v)for v in oldFixed[ids[k]]]for k in sel]).reshape(-1,3),axis=1)>1e-8)) if len(sel) else 0
rec=dict(scope=__doc__,certificate=certName,shape=list(map(int,shape)),parts=[x[2]for x in parts],materialCells=int(mat.sum()),emptyCells=int((~mat).sum()),overlapMaterialCells=int((mD&mS).sum()),deltoidOccupiedBoundaryNodes=len(bdD),serratusOccupiedBoundaryNodes=len(bdS),crossBoundaryNodeOverlap=len(overlap),crossBoundaryMismatchNodes=int((mismatch>1e-8).sum()),crossBoundaryMaxMismatch=float(mismatch.max(initial=0)),deltoidExistingForcedConflicts=conflicts(bdD,Yd),serratusExistingForcedConflicts=conflicts(bdS,Ys),releaseReady=False)
tag=certName.replace('.json.gz','');np.savez_compressed(O/(tag+'-occupied-mask.npz'),mat=mat,mid=parts[0][0],post=parts[1][0],serratus=mS,bdD=np.array(bdD),bdS=np.array(bdS),Yd=Yd,Ys=Ys)
(O/(tag+'-occupied-mask.json')).write_text(json.dumps(rec,indent=2)+'\n');print(rec,flush=True)
