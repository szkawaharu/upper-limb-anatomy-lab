"""Static source origin geometry; independent rig landmarks and bone surface. No new fixed points."""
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

# Source-only anatomical landmark/proximity diagnostic. No new fixed vertex is declared.
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.spatial import cKDTree
O=P('test-results/v077-fascial-field-0700');O.mkdir(parents=True,exist_ok=True)
pose=next(x for x in R['source'] if x['elev']==101);p=next(x for x in pose['rows'] if x['id']=='v60DeltPost')
def arr(p,k,dtype,cols):
 q=p[k];v=get(q['file'].rsplit('/',1)[-1]);assert H(v)==q['sha'];return np.frombuffer(v,dtype).reshape(-1,cols)
V=top['positionsMm'];F=top['faces'].astype(int);mapping=top['clusterIndices'];w=arr(p,'weights','<f4',1).ravel()[mapping];C=arr(p,'rest','<f4',3).astype(float)/s
assert (w==0).sum()==0 and (w==1).sum()==561
bone=Bone('FMA13395.stl',pose['meta']['bones']['scapula']);B=vtk_to_numpy(bone.poly.GetPoints().GetData()).astype(float)
def world(a):
 a=np.array(a,float);return np.c_[-(a[:,0]+14),1.70/s+a[:,2]-1341,a[:,1]+72+.08/s]
def unit(x):return x/np.linalg.norm(x)
def pathdist(P,Q):
 a=[]
 for x,y in zip(Q[:-1],Q[1:]):
  v=y-x;t=np.clip((P-x)@v/(v@v),0,1);a.append(np.linalg.norm(P-x-t[:,None]*v,axis=1))
 return np.min(a,axis=0)
def closest(P):
 Q=np.empty_like(P);d=np.empty(len(P))
 for i,x in enumerate(P):
  out=[0.,0.,0.];d[i]=bone.d.EvaluateFunctionAndGetClosestPoint(x,out);Q[i]=out
 assert np.max(abs(np.linalg.norm(Q-P,axis=1)-abs(d)))<1e-5
 return d,Q
def summary(a):
 return dict(min=float(a.min()),p10=float(np.quantile(a,.1)),p50=float(np.quantile(a,.5)),p90=float(np.quantile(a,.9)),max=float(a.max()),le1=int((a<=1).sum()),le2=int((a<=2).sum()),le5=int((a<=5).sum()),le8=int((a<=8).sum()))
legacy=world([[-95,-57,1320],[-143,-67,1342]]);legacySpine=world([[-62,-46,1321],[-134,-53,1345],[-137,-92,1342]])
TS,AA,AI=world([[-63.87020,-6.27689,1331.10999],[-155.36700,-51.18210,1356.91003],[-91.16020,.02043,1201.5]])
u=unit(AA-TS);vv=AI-TS;v=-unit(vv-u*(vv@u));n=unit(np.cross(u,v));n=n if n[2]>0 else -n;basis=np.stack([u,v,n],1)
L=np.linalg.norm(AA-TS);defloc=lambda X:(X-TS)@basis
BL=defloc(B);VL=defloc(V)
print('source bounds bone',B.min(0),B.max(0),'muscle',V.min(0),V.max(0),'span',L,'basis',basis.tolist(),flush=True)
d,Q=closest(V);QL=defloc(Q);dC,QC=closest(C)
# Explicit pre-motion, rest-only virtual fascial anchor hypotheses.
# Geometry and existing insertion masks are unchanged. Literature supports a
# fascia-mediated connection; rigid coupling is a hypothesis, not a measured
# bone footprint. No use of deformation or contact scores to choose masks.
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components,dijkstra
sectionBytes=P(sys.argv[2]).read_bytes();assert H(sectionBytes)=='f02bce1e6079d7fb4a8d34471e794312071f061033e13d9977d2661d735251f2';ZZ=zipfile.ZipFile(io.BytesIO(sectionBytes))
S=np.load(io.BytesIO(ZZ.read(next(x for x in ZZ.namelist()if x.endswith('origin-section.npz')))));assert np.array_equal(S['vertices'],V) and np.array_equal(S['faces'],F) and np.array_equal(S['clusterIndices'],mapping) and np.array_equal(S['weights'],w)
r=json.loads(ZZ.read(next(x for x in ZZ.namelist()if x.endswith('receipt.json'))));assert r['complete']
Ridge=S['stableRidge'];runs=r['stableRuns'];assert np.allclose(S['basis'],basis,rtol=0,atol=1e-12) and np.allclose(S['TS'],TS,rtol=0,atol=1e-12)
QCt=defloc(QC);RidgeL=defloc(Ridge);sc=np.min([pathdist(QC,Ridge[i:j])for i,j in runs],axis=0);vo=QCt[:,1]-np.interp(QCt[:,0],RidgeL[:,0],RidgeL[:,1]);cw=arr(p,'weights','<f4',1).ravel();CF=arr(p,'faces','<u4',3).astype(int)
assert (cw==0).sum()==0 and (cw==1).sum()==235
E=np.unique(np.sort(CF[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);elen=np.linalg.norm(C[E[:,1]]-C[E[:,0]],axis=1);assert np.all(elen>0);G=coo_matrix((np.r_[elen,elen],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(C),len(C))).tocsr()
members=np.bincount(mapping,minlength=len(C));rows=[]
for tag,pd in [('core2',2.),('core5',5.)]:
 rawSel=S[tag];hit=np.bincount(mapping[rawSel],minlength=len(C));frac=hit/np.maximum(members,1)
 direct=(cw!=1)&(abs(dC)<=2.)&(sc<=pd)&(abs(vo)<=pd)&(QCt[:,0]>=RidgeL[0,0])&(QCt[:,0]<=RidgeL[-1,0])
 # Conservative: both exact actual cluster point and retained raw support.
 cand=direct&(members>0)&(frac>=.5)
 ix=np.flatnonzero(cand);sub=G[ix][:,ix];nc,lab=connected_components(sub,directed=False);counts=np.bincount(lab);sizes=sorted(counts.tolist(),reverse=True);core=np.zeros(len(C),bool)
 for j in range(nc):
  ids=ix[lab==j];hasTri=np.isin(CF,ids).all(1).any()
  if len(ids)>=3 and hasTri:core[ids]=True
 assert core.any() and not (core&(cw==1)).any()
 gd=dijkstra(G,indices=np.flatnonzero(core),min_only=True);t=np.clip(gd/8.,0,1);fade=(t*t*(3-2*t)).astype('<f4');fade[core]=0;fade[cw==1]=1
 # Pure rest-defined multiplier applies to the exact pre-regularized legacy
 # source weights later in the browser, not the already regularized exported field.
 assert np.array_equal(np.flatnonzero(fade==0),np.flatnonzero(core))
 out=O/f'{tag}-multiplier.f32';out.write_bytes(fade.tobytes());np.save(O/f'{tag}-mask.npy',core)
 rec={'tag':tag,'boneGapThresholdMm':2.,'stableCrestProjectionThresholdMm':pd,'rawCoverageFractionAtLeast':.5,'directCount':int(direct.sum()),'rawRetainedClusterCount':int((hit>0).sum()),'intersectionCount':int(cand.sum()),'componentSizes':sizes,'virtualAnchorCount':int(core.sum()),'removedTinyOrNoTriangle':int(cand.sum()-core.sum()),'insertionRetained':int((cw==1).sum()),'supportIds':np.flatnonzero(core).tolist(),'sourceWeightsMinMax':[float(cw[core].min()),float(cw[core].max())],'sourceBoneAbsoluteDistanceMm':summary(abs(dC[core])),'sourceStableCrestProjectionMm':summary(sc[core]),'sourceUextent':[float(QCt[core,0].min()),float(QCt[core,0].max())],'fadeTransitionMm':8.,'nontrivialMultiplierCount':int((fade<1).sum()),'multiplierSHA':H(out.read_bytes())}
 rows.append(rec);print(json.dumps({k:v for k,v in rec.items()if k!='supportIds'}),flush=True)
out={'scope':'Two anatomy-informed but still estimated virtual fascial-coupling hypotheses; all geometry and existing exact masks unchanged. The atlas has no validated fascia segmentation. No clinical or release claim.','literature':['https://pmc.ncbi.nlm.nih.gov/articles/PMC3042752/','https://pmc.ncbi.nlm.nih.gov/articles/PMC4694164/','https://pmc.ncbi.nlm.nih.gov/articles/PMC2686534/'],'sourceRestSHA':p['rest']['sha'],'sourceFacesSHA':p['faces']['sha'],'sourceRegularizedWeightsSHA':p['weights']['sha'],'sourceSectionArtifactSHA':H(sectionBytes),'rows':rows,'complete':True,'releaseReady':False};(O/'receipt.json').write_text(json.dumps(out,indent=2))
