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
O=P('test-results/v077-origin-geometry-0700');O.mkdir(parents=True,exist_ok=True)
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
# Bone-only posterior crest estimator in cross-sections around existing independent
# TS and AA surface landmark estimates. Use THREE transverse windows, no muscle
# vertices are used to decide the crest. This is a geometric sensitivity band.
ridges={}
for half in [8.,12.,18.]:
 pts=[];counts=[]
 for x in np.linspace(0,L,25):
  z=np.flatnonzero((abs(BL[:,0]-x)<=max(3,L/50))&(abs(BL[:,1])<=half))
  if not len(z):continue
  # Mean of the posterior-most surface samples within 1mm (reduce STL sampling bias).
  z=z[BL[z,2]>=BL[z,2].max()-1.0];pts.append(B[z].mean(0));counts.append(len(z))
 ridge=np.array(pts);ridges[str(half)]=ridge
 print('ridge',half,'bins',len(ridge),'max jump',float(np.max(np.linalg.norm(np.diff(ridge,axis=0),axis=1))),flush=True)
Qline=np.array([TS,AA])
paths={'legacyDeltoid':legacy,'legacyTrapeziusSpine':legacySpine,'rigTS_AA':Qline,**{'ridge'+k:v for k,v in ridges.items()}}
out={'scope':'Original pinned static mesh geometry; source landmark relation only, not measured attachment or clinical proof','sourceAtlas':'BodyParts3D 3.0 pinned original source; both bones and muscle data preserved','sourceHashes':{k:H((AT/k).read_bytes())for k in ['FMA13395.stl','FMA34684.stl']},'exactOriginPins':int((w==0).sum()),'exactInsertionRawPins':int((w==1).sum()),'boneVertices':len(B),'muscleRestSafeVertices':len(V),'clusterVertices':len(C),'rigLandmarks':{'TS':TS.tolist(),'AA':AA.tolist(),'AI':AI.tolist(),'basis':basis.tolist(),'lengthMm':float(L)},'pathStats':{},'contactRegions':[]}
for key,path in paths.items():
 # Compare path points to bone surface using fixed equally spaced samples
 U=np.concatenate([np.linspace(a,b,max(2,int(np.linalg.norm(b-a))+1)) for a,b in zip(path[:-1],path[1:])]);ds,qs=closest(U)
 out['pathStats'][key]={'verticesMm':path.tolist(),'pathBoneAbs':summary(abs(ds)),'muscleToPath':summary(pathdist(V,path)),'clusterToPath':summary(pathdist(C,path)),'contactProjectionsToPath':summary(pathdist(Q,path))}
# Independent source full muscle (raw vertices) and exact retained subset:
r=vtk.vtkSTLReader();r.SetFileName(str(AT/'FMA34684.stl'));r.Update();Mraw=world(vtk_to_numpy(r.GetOutput().GetPoints().GetData()));dRaw,QRaw=closest(Mraw)
out['rawMuscle']={'vertices':len(Mraw),'scapulaAbs':summary(abs(dRaw)),'legacyMin':float(pathdist(Mraw,legacy).min()),'rigLineMin':float(pathdist(Mraw,Qline).min())}
for name,sel in [('all',np.ones(len(V),bool)),('lowest1pct',w<=np.quantile(w,.01)),('lowest5pct',w<=np.quantile(w,.05)),('insertion',w==1),('boneWithin2',abs(d)<=2),('boneWithin5',abs(d)<=5)]:
 if not sel.any():continue
 q=QL[sel];x=VL[sel];j={'id':name,'count':int(sel.sum()),'sourceDistanceAbs':summary(abs(d[sel])),'localProjectionBounds':[q.min(0).tolist(),q.max(0).tolist()],'localMuscleBounds':[x.min(0).tolist(),x.max(0).tolist()],'projectionPathDist':{k:summary(pathdist(Q[sel],p0)) for k,p0 in paths.items()},'musclePathDist':{k:summary(pathdist(V[sel],p0)) for k,p0 in paths.items()}}
 out['contactRegions'].append(j)
# Plot only actual source vertices and geometric projection bands. No anatomy label beyond proxy.
fig,ax=plt.subplots(2,3,figsize=(16,10),layout='constrained')
for j,(a,b,label)in enumerate([(0,1,'u-v (plane)'),(0,2,'u-n (posterior depth)'),(1,2,'v-n')]):
 ax[0,j].scatter(BL[:,a],BL[:,b],s=.3,c='#81868b',alpha=.5,label='scapula')
 ax[0,j].scatter(VL[:,a],VL[:,b],s=.3,c='#c75952',alpha=.35,label='posterior deltoid mesh')
 ax[1,j].scatter(BL[:,a],BL[:,b],s=.3,c='#81868b',alpha=.25)
 for key,path in paths.items():
  if key not in ('legacyDeltoid','legacyTrapeziusSpine','rigTS_AA','ridge12.0'):continue
  P0=defloc(path);col={'legacyDeltoid':'#f69616','legacyTrapeziusSpine':'#c79c12','rigTS_AA':'#1976d2','ridge12.0':'#009245'}[key]
  for i in [0,1]:ax[i,j].plot(P0[:,a],P0[:,b],'-o',ms=2,lw=1.5,c=col,label=key)
 sel=abs(d)<=2
 ax[1,j].scatter(QL[sel,a],QL[sel,b],s=5,c=w[sel],cmap='plasma',vmin=0,vmax=.25,label='source projection within2mm')
 for i in [0,1]:
  ax[i,j].set_aspect('equal');ax[i,j].grid(alpha=.15);ax[i,j].set_title(label+(' raw mesh'if i==0 else 'close-source projections'));ax[i,j].legend(markerscale=3,fontsize=7,loc='best')
fig.savefig(O/'origin-geometry.png',dpi=140);plt.close(fig)
np.savez_compressed(O/'origin-geometry.npz',vertices=V,faces=F,weights=w,scapulaVertices=B,closest=Q,signed=d,basis=basis,TS=TS,AA=AA,AI=AI,legacy=legacy,legacySpine=legacySpine,ridge8=ridges['8.0'],ridge12=ridges['12.0'],ridge18=ridges['18.0'])
out['complete']=True;out['releaseReady']=False;(O/'receipt.json').write_text(json.dumps(out,indent=2))
print(json.dumps({k:{'pathBoneAbs':v['pathBoneAbs'],'muscleToPath':v['muscleToPath'],'clusterToPath':v['clusterToPath']}for k,v in out['pathStats'].items()}),flush=True)
print('region summary',json.dumps([{k:v for k,v in r.items()if k in ['id','count','sourceDistanceAbs','localProjectionBounds','projectionPathDist']}for r in out['contactRegions']]),flush=True)
