"""Original actual clustered attachment masks across all 17 source muscles; source-only diagnostic."""
from pathlib import Path as P
import numpy as np,json,hashlib,time
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,vstack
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


O=P('test-results/v077-all-origin-audit-0700');O.mkdir(parents=True,exist_ok=True)
pose=next(x for x in R['source']if x['elev']==101)
def arr(p,k,dtype,cols):
 q=p[k];v=get(q['file'].rsplit('/',1)[-1]);assert H(v)==q['sha'];return np.frombuffer(v,dtype).reshape(-1,cols)
def q(x):
 return None if not len(x) else {'min':float(x.min()),'median':float(np.median(x)),'p95':float(np.quantile(x,.95)),'max':float(x.max()),'le1':int((x<=1).sum()),'le5':int((x<=5).sum()),'gt10':int((x>10).sum())}
bones={k:Bone(fn,pose['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
rows=[]
for p in pose['rows']:
 V=arr(p,'rest','<f4',3).astype(float)/s;w=arr(p,'weights','<f4',1).ravel();actual=arr(p,'positions','<f4',3).astype(float)/s;df=p['definition'];r={'id':p['id'],'vertices':len(V),'originBones':df['originBones'],'insertionBones':df['insertionBones'],'exactOriginCount':int((w==0).sum()),'exactInsertionCount':int((w==1).sum()),'weightExtrema':[float(w.min()),float(w.max())],'attachmentDefinitions':[{'bone':x['bone'],'kind':x['kind'],'count':len(x['indices']),'confidence':x['confidence']}for x in df['attachments']],'directBoneGroups':[]}
 for kind,mask in [('origin',w==0),('insertion',w==1)]:
  for bone in df[kind+'Bones']:
   if bone not in bones:continue
   B=bones[bone];b=pose['meta']['bones'][bone];S=Rotation.from_quat(b['q']).apply(V[mask]-np.array(b['rest'])/s)+np.array(b['p'])/s
   r['directBoneGroups'].append({'kind':kind,'bone':bone,'count':int(mask.sum()),'restDistanceAbs':q(abs(B.signed(V[mask],False,1e6)))if mask.any()else None,'posedDistanceAbs':q(abs(B.signed(actual[mask],True,1e6)))if mask.any()else None,'rigidPositionErrorMm':q(np.linalg.norm(actual[mask]-S,axis=1))})
 rows.append(r);print(json.dumps(r),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':len(rows)==17,'releaseReady':False},indent=2))
