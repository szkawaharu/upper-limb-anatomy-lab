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
O=P('test-results/v077-origin-section-0700');O.mkdir(parents=True,exist_ok=True)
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
# Independent section geometry: intersect source triangles with plane u=x, then
# compute posterior extremes within each fixed transverse window. No vertex
# density selection, no muscle or motion data in geometric crest estimate.
cells=vtk_to_numpy(bone.poly.GetPolys().GetData());assert np.all(cells.reshape(-1,4)[:,0]==3);BF=cells.reshape(-1,4)[:,1:]
tri=BL[BF]
def section(x):
 sel=(tri[:,:,0].min(1)<=x)&(tri[:,:,0].max(1)>=x);T=tri[sel];segments=[]
 for a in T:
  pts=[]
  for i,j in [(0,1),(1,2),(2,0)]:
   p,q=a[i],a[j];den=q[0]-p[0]
   if abs(den)<1e-12:
    if abs(p[0]-x)<1e-10:pts.extend([p,q])
   else:
    t=(x-p[0])/den
    if -1e-12<=t<=1+1e-12:pts.append(p+t*(q-p))
  if len(pts)>=2:
   P=np.unique(np.round(pts,10),axis=0)
   if len(P)>=2:
    ix=np.argmax(np.linalg.norm(P-P[0],axis=1));segments.append(np.array([P[0],P[ix]]))
 return np.array(segments).reshape(-1,2,3)
def maxpost(S,h):
 # Clip each exact segment to -h<=v<=h and take point with largest n.
 if not len(S):return None
 candidates=[]
 for p,q in S:
  if abs(p[1])<=h:candidates.append(p)
  if abs(q[1])<=h:candidates.append(q)
  for y in [-h,h]:
   if (p[1]-y)*(q[1]-y)<0:
    t=(y-p[1])/(q[1]-p[1]);candidates.append(p+t*(q-p))
 if not candidates:return None
 return max(candidates,key=lambda p:p[2])
xs=np.linspace(0,L,70)[1:-1];paths={};locpaths={};bound={}
for window in [8,12,18,24,30]:
 pts=[]
 for x in xs:
  s0=section(x);pt=maxpost(s0,window)
  if pt is not None:pts.append(pt)
 P0=np.array(pts);W0=P0@basis.T+TS;locpaths[str(window)]=P0;paths[str(window)]=W0;bound[str(window)]=int((abs(P0[:,1])>=window-1e-6).sum())
# Stable posterior maximum across broader windows; narrow windows are sensitivity only.
a,b,c=[locpaths[str(h)]for h in [18,24,30]]
assert len(a)==len(b)==len(c) and np.allclose(a[:,0],b[:,0],rtol=0,atol=1e-8) and np.allclose(a[:,0],c[:,0],rtol=0,atol=1e-8)
sep=np.maximum(np.linalg.norm(a-b,axis=1),np.linalg.norm(b-c,axis=1))
stable=(sep<=2.) & (abs(b[:,1])<24-1e-6) & (abs(c[:,1])<30-1e-6)
stableRuns=[];start=None
for i,q in enumerate(np.r_[stable,False]):
 if q and start is None:start=i
 if not q and start is not None:
  if i-start>=2:stableRuns.append((start,i))
  start=None
def stableDist(points):
 if not stableRuns:return np.full(len(points),np.inf)
 return np.min([pathdist(points,paths['24'][i:j]) for i,j in stableRuns],axis=0)
# Independently classified source proximity bands, excluding exact insertion.
# Strict support uses |bone gap|<=2mm (atlas nominal voxel scale) AND projection
# within 2mm of stable exact posterior surface crest or below it within anatomical
# fascial region. Wider bands are sensitivity probes, not claimed boundaries.
dpath=stableDist(Q);ridgeAll=paths['24'];crestV=np.interp(QL[:,0],locpaths['24'][:,0],locpaths['24'][:,1])
vOffset=QL[:,1]-crestV
selBase=(w!=1)&(QL[:,0]>=locpaths['24'][0,0])&(QL[:,0]<=locpaths['24'][-1,0])
regions={}
for name,bd,pd,vd in [('core2',2.,2.,2.),('core5',2.,5.,5.),('fascia2_5',2.,5.,8.),('fascia5_8',5.,8.,12.)]:
 sel=selBase&(abs(d)<=bd)&(dpath<=pd)&(vOffset<=vd)&(vOffset>=-vd)
 regions[name]=sel
# Component connectivity on actual rest-safe triangular source. Report exact
# raw IDs and clusters without assigning fixed weights.
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def comp(sel):
 ix=np.flatnonzero(sel);m=np.full(len(V),-1,int);m[ix]=np.arange(len(ix));e=E[sel[E].all(1)]
 A=coo_matrix((np.ones(2*len(e)),(np.r_[m[e[:,0]],m[e[:,1]]],np.r_[m[e[:,1]],m[e[:,0]]])),shape=(len(ix),len(ix))).tocsr();k,l=connected_components(A,directed=False);cc=np.bincount(l)if len(l)else np.array([],int);return sorted(cc.tolist(),reverse=True)
out={'scope':'Independent triangle-plane sections and atlas contact hypotheses, no measured footprint/no production pin changes','stableWindow':'18/24/30mm max posterior surface; stable if differences <=2mm and not clipped by wider windows','basis':basis.tolist(),'TS':TS.tolist(),'AA':AA.tolist(),'AI':AI.tolist(),'windows':{},'stableRuns':[(int(i),int(j))for i,j in stableRuns],'stableCount':int(stable.sum()),'sampleCount':len(stable),'stableSpanU':[[float(b[i,0]),float(b[j-1,0])]for i,j in stableRuns],'regions':{}}
for k,p0 in paths.items():
 ds,qs=closest(p0);out['windows'][k]={'pointsMm':p0.tolist(),'clipped':bound[k],'maxJumpMm':float(np.max(np.linalg.norm(np.diff(p0,axis=0),axis=1))),'maxSurfaceDistance':float(abs(ds).max()),'muscleToPath':summary(pathdist(V,p0))}
for k,sel in regions.items():
 if not sel.any():out['regions'][k]={'count':0};continue
 c=np.unique(mapping[sel]);out['regions'][k]={'count':int(sel.sum()),'clusters':len(c),'componentSizes':comp(sel),'weightRange':[float(w[sel].min()),float(w[sel].max())],'uBounds':[float(QL[sel,0].min()),float(QL[sel,0].max())],'vOffsetBounds':[float(vOffset[sel].min()),float(vOffset[sel].max())],'boneAbs':summary(abs(d[sel])),'projectionStableDistance':summary(dpath[sel]),'rawVertexIds':np.flatnonzero(sel).tolist(),'clusterIds':c.tolist()}
# Plot posterior-plane and depth sections; true bone point projection markers,
# no added anchors yet.
fig,ax=plt.subplots(2,2,figsize=(13,10),layout='constrained')
for j,(a0,b0)in enumerate([(0,1),(0,2)]):
 for i in [0,1]:
  A=ax[i,j];A.scatter(BL[:,a0],BL[:,b0],s=.25,c='#929292',alpha=.4)
  if i==0:A.scatter(VL[:,a0],VL[:,b0],s=.3,c='#b95750',alpha=.3)
  for k,C0 in [('12','#d9a91e'),('18','#25a1c2'),('24','#007d38'),('30','#7e4ea0')]:
   P0=locpaths[k];A.plot(P0[:,a0],P0[:,b0],lw=1,label=k+'mm',color=C0)
  if i:
   for k,co in [('core2','#0066cc'),('core5','#11aabb'),('fascia5_8','#a33d7a')]:
    sel=regions[k];A.scatter(QL[sel,a0],QL[sel,b0],s=7,label=k,c=co,alpha=.5)
  A.set_aspect('equal');A.grid(alpha=.15);A.legend(fontsize=8);A.set_title(('source geometry'if i==0 else 'projected contact hypotheses')+(' u-v'if j==0 else ' u-n'))
fig.savefig(O/'origin-section.png',dpi=140);plt.close(fig)
np.savez_compressed(O/'origin-section.npz',vertices=V,faces=F,weights=w,clusterIndices=mapping,projection=Q,signed=d,stableProjectionDist=dpath,vOffset=vOffset,basis=basis,TS=TS,AA=AA,AI=AI,stableRidge=paths['24'],stable=stable,**regions)
out['complete']=True;out['releaseReady']=False;(O/'receipt.json').write_text(json.dumps(out,indent=2))
print('section summary',json.dumps({k:{a:b for a,b in v.items()if a!='pointsMm'}for k,v in out['windows'].items()}),flush=True);print('stable',out['stableCount'],out['sampleCount'],out['stableSpanU'],flush=True)
print('regions',json.dumps({k:{a:b for a,b in v.items()if a not in ('rawVertexIds','clusterIds')}for k,v in out['regions'].items()}),flush=True)
