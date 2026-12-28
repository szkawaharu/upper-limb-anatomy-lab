"""Independent adjacent-muscle separating-support and contact/local-volume diagnostic, exact stage2 starting state; not accepted geometry."""
from pathlib import Path as P
import numpy as np,json,hashlib,time
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,vstack,diags
from scipy.sparse.csgraph import dijkstra
import io,zipfile,zlib,gzip,os,sys,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
Rdir=P('research');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();AT=P(os.environ.get('ATLAS_CACHE','/tmp/upper-limb-atlas'))
def pack(name):
 m=json.loads((Rdir/f'v077-20261229-0530-{name}-manifest.json').read_text());a=[]
 for p in m['parts']:
  b=(Rdir/p['name']).read_bytes();assert len(b)==p['bytes']and H(b)==p['sha256'];a.append(b)
 b=b''.join(a);assert H(b)==m['sha256'];return b,m
raw=P(sys.argv[1]).read_bytes();assert H(raw)=='1130c607a8446bd8e138d6a38eb9972b952d7f7ee9948fa523fc7ac23fe38e30';Z=zipfile.ZipFile(io.BytesIO(raw))
def get(n):
 k=[x for x in Z.namelist()if x.rsplit('/',1)[-1]==n];assert len(k)==1,n;return Z.read(k[0])
R=json.loads(get('receipt.json'));z,zm=pack('restsafe-topology');top=np.load(io.BytesIO(z));raw,rm=pack('restsafe-linear');rr=next(x for x in rm['rows']if x['elev']==101);b=zlib.decompress(raw[rr['offset']:rr['offset']+rr['packedBytes']]);assert H(b)==rr['sha256']
class Bone:
 def __init__(self,fn,rig):
  r=vtk.vtkSTLReader();r.SetFileName(str(AT/fn));r.Update();poly=vtk.vtkPolyData();poly.DeepCopy(r.GetOutput());xyz=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(xyz[:,0]+14),1.70/s+xyz[:,2]-1341,xyz[:,1]+72+.08/s];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));poly.SetPoints(pts);self.poly=poly;self.d=vtk.vtkImplicitPolyDataDistance();self.d.SetInput(poly);self.rot=Rotation.from_quat(rig['q']);self.p=np.array(rig['p'])/s;self.rest=np.array(rig['rest'])/s;self.lo=v.min(0);self.hi=v.max(0)
 def back(self,z):return self.rot.inv().apply(z-self.p)+self.rest
 def signed(self,z,pose=True,margin=0):
  Z=self.back(z)if pose else z;v=np.linalg.norm(np.maximum(np.maximum(self.lo-Z,Z-self.hi),0),axis=1);ix=np.flatnonzero(v<=margin)
  for i in ix:v[i]=self.d.EvaluateFunction(Z[i])
  return v
 def grad(self,z):
  Z=self.back(z);v=np.empty_like(Z)
  for i,a in enumerate(Z):g=[0.,0.,0.];self.d.EvaluateGradient(a,g);v[i]=g
  return self.rot.apply(v)

from scipy.spatial import cKDTree
N=top;V=N['positionsMm'];F=N['faces'].astype(int);mapping=N['clusterIndices'];norm=lambda x:np.linalg.norm(x,axis=-1)
pose=next(x for x in R['source']if x['elev']==101);p=next(x for x in pose['rows']if x['id']=='v60DeltPost');wb=get(p['weights']['file'].rsplit('/',1)[-1]);assert H(wb)==p['weights']['sha'];w=np.frombuffer(wb,'<f4')[mapping];pin=(w==0)|(w==1);assert pin.sum()==561
Y=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/s
Cbytes=(Rdir/'v077-20261229-0600-101-contact-volume-stage2.f32').read_bytes();assert H(Cbytes)=='6873402868ffaf0389ffd5719b9d13f683126d6f4d2d3656da4fd8803cd8f182'
C=np.frombuffer(Cbytes,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(Y[pin],C[pin])
if len(sys.argv)>2:
 # For future CI candidate comparison, take exact saved f32 and require an explicit expected digest.
 Cbytes=P(sys.argv[2]).read_bytes();assert H(Cbytes)==sys.argv[3];C=np.frombuffer(Cbytes,'<f4').reshape(-1,3).astype(float)/s;assert C.shape==Y.shape and np.array_equal(Y[pin],C[pin])
O=P('test-results/v077-stage2-pair-audit-0630');O.mkdir(parents=True,exist_ok=True)
def sat(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B
 na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);cross=np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3)
 axes=np.concatenate([na[:,None],nb[:,None],cross],1);ln=norm(axes);axes/=np.maximum(ln[:,:,None],1e-30)
 pa=np.einsum('nvi,nki->nkv',A,axes);pb=np.einsum('nvi,nki->nkv',B,axes)
 ga=pa.min(2)-pb.max(2);gb=pb.min(2)-pa.max(2);gap=np.maximum(ga,gb);gap[ln<1e-10]=-np.inf;ix=gap.argmax(1);ii=np.arange(len(A));u=axes[ii,ix]*(np.where(ga[ii,ix]>=gb[ii,ix],1,-1)[:,None])
 return gap[ii,ix],u
# Broad phase covers each triangle's complete bounding sphere then exact AABB.
# Confirm nonseparated SAT pairs independently with VTK. Uncertain pairs are
# recorded separately, rather than interpreting SAT alone as proven contact.
tri=vtk.vtkTriangle.TrianglesIntersect
assert tri([0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[.2,.2,-1.],[.2,.2,1.],[.7,.2,0.])==1
assert tri([0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[2.,2.,0.],[3.,2.,0.],[2.,3.,0.])==0
def enumerate_pairs(A,B,fa=None,fb=None,self_=False):
 ac=A.mean(1);ar=np.max(norm(A-ac[:,None]),axis=1);bc=B.mean(1);br=np.max(norm(B-bc[:,None]),axis=1);tree=cKDTree(bc);hits=set();uncertain=set();aabb=0
 for st in range(0,len(A),500):
  aa=ac[st:st+500];rr=ar[st:st+500];ls=tree.query_ball_point(aa,rr+br.max()+1e-7);ii=np.repeat(np.arange(st,st+len(aa)),[len(x)for x in ls]);jj=np.concatenate([np.asarray(v,int)for v in ls]);ok=norm(ac[ii]-bc[jj])<=ar[ii]+br[jj]+1e-7
  if self_:ok&=ii<jj
  ii=ii[ok];jj=jj[ok];aa=A[ii];bb=B[jj];ok=((aa.min(1)<=bb.max(1)+1e-7)&(bb.min(1)<=aa.max(1)+1e-7)).all(1)
  if self_:ok&=~(fa[ii,:,None]==fb[jj,None,:]).any((1,2))
  ii=ii[ok];jj=jj[ok];aa=A[ii];bb=B[jj];aabb+=len(ii)
  for k in range(0,len(ii),4000):
   i=ii[k:k+4000];j=jj[k:k+4000];a=aa[k:k+4000];b=bb[k:k+4000];gap,_=sat(a,b);sel=gap<=1e-7
   for x,y,ta,tb,d in zip(i[sel],j[sel],a[sel],b[sel],gap[sel]):
    if tri(*ta.tolist(),*tb.tolist()):hits.add((int(x),int(y)))
    else:uncertain.add((int(x),int(y)))
 return hits,uncertain,aabb
def arr(p,k,dtype):
 q=p[k];a=get(q['file'].rsplit('/',1)[-1]);assert H(a)==q['sha'];return np.frombuffer(a,dtype).reshape(-1,3)
def details(x,y):
 h0,u0,n0=x;h1,u1,n1=y;return {'baseIntersections':len(h0),'candidateIntersections':len(h1),'newIntersections':len(h1-h0),'removedIntersections':len(h0-h1),'baseUnresolved':len(u0),'candidateUnresolved':len(u1),'newUnresolved':len(u1-u0),'baseAabb':n0,'candidateAabb':n1,'newIntersectionPairs':sorted(h1-h0),'newUnresolvedPairs':sorted(u1-u0)}
rows=[]
for p in pose['rows']:
 if p['id']=='v60DeltPost':continue
 Vb=arr(p,'positions','<f4').astype(float)/s;G=arr(p,'faces','<u4').astype(int);r=details(enumerate_pairs(Y[F],Vb[G]),enumerate_pairs(C[F],Vb[G]));r['id']=p['id'];rows.append(r);print(json.dumps({k:v for k,v in r.items()if not k.endswith('Pairs')}),flush=True)
 (O/'receipt.json').write_text(json.dumps({'candidateSha':H(Cbytes),'rows':rows,'complete':False,'releaseReady':False},indent=2))
r=details(enumerate_pairs(Y[F],Y[F],F,F,True),enumerate_pairs(C[F],C[F],F,F,True));r['id']='self-nonshared';rows.append(r);print(json.dumps({k:v for k,v in r.items()if not k.endswith('Pairs')}),flush=True)
(O/'receipt.json').write_text(json.dumps({'candidateSha':H(Cbytes),'scope':'Static nonshared triangle diagnostic on actual stock muscles; VTK/SAT disagreement unresolved, shared and continuous checks remain','rows':rows,'complete':True,'releaseReady':False},indent=2))
