"""Independent actual source artifact + exact native selected endpoints.
Diagnose free/owner constraints of highest remaining 90-degree contacts.
Uses source-relative static intersection diagnostics, not release acceptance."""
from pathlib import Path as P
import json,zlib,base64,hashlib,sys
import numpy as np
from scipy.spatial.transform import Rotation
from rtree.index import Index,Property
import vtk
sys.path.insert(0,str(P('scripts/experimental')))
from linear_swept_separation import certify_batch,EPS
W=P('test-results/v077-trap-levator-depth1500');W.mkdir(parents=True,exist_ok=True)
A=next(x.parent for x in P('/tmp/stock1500').rglob('receipt.json'));R=P('research');s=.00555;H=lambda x:hashlib.sha256(x).hexdigest();J=lambda p:json.loads(p.read_text());N=lambda x:np.linalg.norm(x,axis=-1)
def getpack(name):
 m=J(R/name);raw=zlib.decompress(base64.b64decode(''.join((R/p).read_text()for p in m['parts'])));assert H(raw)==m['payloadSha256'];q=json.loads(raw);result={}
 for f in q['files']:
  b=zlib.decompress(base64.b64decode(f['data']));assert H(b)==f['sha256']and len(b)==f['bytes'];result[f['name']]=b
 return result
def oldpack(prefix,total,expected):
 rows=[J(R/f'{prefix}{i}.json')for i in range(1,total+1)];assert all(x['part']==i+1 and x['total']==total for i,x in enumerate(rows))
 raw=zlib.decompress(base64.b64decode(''.join(x['data']for x in rows)));assert H(raw)==expected;q=json.loads(raw);out={}
 for x in q['files']:
  b=zlib.decompress(base64.b64decode(x['data']));assert H(b)==x['sha'] and len(b)==x['bytes'];out[x['sha']]=b
 return out
tr=getpack('v077-20261229-0100-trap90-absolute-manifest.json');src=getpack('v077-20261229-0100-source-rest-manifest.json');dp=getpack('v077-20261229-0000-actual-manifest.json');pin=json.loads(tr['exact90-pin-proof.json'])
faces=oldpack('v077-20261228-1730-actual-native55-payload-part',35,'8a89cf1a81bad30fc303ca512e287e340b151aa7bd55713c424ba78a727692ce')
faces.update(oldpack('v077-20261228-1830-native-deltoid55-payload-part',13,'774e712503dc174ff0cf3579111849101e45a56424473e395c7b61b7573e881b'))
rect=J(A/'receipt.json');pose=next(x for x in rect['poses']if x['fullPose']['elev']==90);assert pose['bones']==pin['bones'];assert len(pose['rows'])==17 and rect['complete']
stock={}
for row in pose['rows']:
 q={}
 for k in ('rest','positions','faces','weights','lane','material'):
  f=row[k];b=(A/f['file']).read_bytes();assert H(b)==f['sha']and len(b)==f['bytes'];q[k]=b
 x=np.frombuffer(q['rest'],'<f4').reshape(-1,3).astype(float)/s;f=np.frombuffer(q['faces'],'<u4').reshape(-1,3).astype(int);y=np.frombuffer(q['positions'],'<f4').reshape(-1,3).astype(float)/s
 w=np.frombuffer(q['weights'],'<f4');c=((w==0)|(w==1));stock[row['id']]=(x,f,y,c)
names={'trap':'v59TrapUpper','mid':'v60DeltMid','post':'v60DeltPost'};regs=stock.copy();checks=[]
for rr in pin['rows']:
 k=rr['kind'];x=np.frombuffer(src[k+'-rest.f64'],'<f8').reshape(-1,3);c=np.frombuffer(src[k+'-classes.u8'],'u1');f=np.frombuffer(faces[rr['fSHA']],'<u4').reshape(-1,3).astype(int)
 raw=tr['trap90-exact.f32']if k=='trap' else dp[k+'90-exact.f32'];assert H(raw)==rr['vSHA'];y=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/s
 assert H(x.tobytes())==rr['restSHA'] and H(c.tobytes())==rr['classesSHA'] and H(f.astype('<u4').tobytes())==rr['fSHA']
 for j,owner in enumerate(rr['pins'],1):
  q=x[c==j]*s;name=owner['owner']
  if name!='trunk':b=pin['bones'][name];q=Rotation.from_quat(b['q']).apply(q-np.array(b['rest']))+b['p']
  err=float(N(y[c==j]*s-q).max()/s);assert err<.00003;checks.append({'kind':k,'owner':name,'count':int((c==j).sum()),'maxMm':err})
 regs[names[k]]=(x,f,y,c>0)

# Surface-based depth audit is only signed when the test volume is closed.
# Compare exact same source and posed vertices, edge midpoints, face centroids.
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
def topology(X,F):
 e=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);u,c=np.unique(e,axis=0,return_counts=True)
 p=X-X.mean(0);vol=float(np.einsum('ij,ij->i',p[F[:,0]],np.cross(p[F[:,1]],p[F[:,2]])).sum()/6)
 return {'vertices':len(X),'faces':len(F),'boundaryEdges':int((c==1).sum()),'nonmanifoldEdges':int((c>2).sum()),'signedVolumeMm3':vol}
class Surface:
 def __init__(self,X,F):
  self.X=X;self.F=F;self.tri=X[F];p=vtk.vtkPoints();p.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));cells=vtk.vtkCellArray()
  conn=np.ascontiguousarray(np.c_[np.full(len(F),3),F].astype(np.int64)).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(conn,deep=True));poly=vtk.vtkPolyData();poly.SetPoints(p);poly.SetPolys(cells)
  self.poly=poly;self.loc=vtk.vtkStaticCellLocator();self.loc.SetDataSet(poly);self.loc.BuildLocator();self.imp=vtk.vtkImplicitPolyDataDistance();self.imp.SetInput(poly)
 def distance(self,Q):
  signed=np.empty(len(Q));ids=np.empty(len(Q),int);nearest=np.empty_like(Q)
  for i,x in enumerate(Q):
   p=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);d=vtk.reference(0.);self.loc.FindClosestPoint(x,p,ci,si,d);nearest[i]=p;ids[i]=int(ci);signed[i]=self.imp.EvaluateFunction(x)
  return signed,ids,nearest
 def winding(self,p):
  a,b,c=(self.tri-p).transpose(1,0,2);na=np.linalg.norm(a,axis=1);nb=np.linalg.norm(b,axis=1);nc=np.linalg.norm(c,axis=1);num=np.einsum('ij,ij->i',a,np.cross(b,c));den=na*nb*nc+np.einsum('ij,ij->i',a,b)*nc+np.einsum('ij,ij->i',b,c)*na+np.einsum('ij,ij->i',c,a)*nb
  return float(np.arctan2(num,den).sum()/(2*np.pi))
def samples(X,F,C):
 E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 return np.concatenate([X,X[E].mean(1),X[F].mean(1)]),np.r_[C,C[E].all(1),C[F].all(1)],E
L,LF,LY,LC=regs['v58Levator'];T,TF,TY,TC0=regs['v59TrapUpper']
topo={'trapRest':topology(T,TF),'trapPose':topology(TY,TF),'levatorRest':topology(L,LF),'levatorPose':topology(LY,LF)};print('TRAP_LEV_TOPOLOGY',json.dumps(topo),flush=True)
s0=Surface(T,TF);s1=Surface(TY,TF);Q0,fix,E=samples(L,LF,LC);Q1,fix1,_=samples(LY,LF,LC);assert np.array_equal(fix,fix1)
# Full vertex/edge midpoint/face centroid set, not selection based on contact.
p0,f0,n0=s0.distance(Q0);p1,f1,n1=s1.distance(Q1)
a=np.maximum(-p0,0);b=np.maximum(-p1,0);delta=b-a
bad=np.flatnonzero(delta>.1);top=bad[np.argsort(delta[bad])[-min(64,len(bad)):]];rng=np.random.default_rng(1500);inside=np.flatnonzero(p1<0);rnd=rng.choice(inside,min(32,len(inside)),replace=False)if len(inside)else [];outside=np.flatnonzero(p1>0);ext=rng.choice(outside,min(32,len(outside)),replace=False)if len(outside)else []
witness=np.unique(np.r_[top,rnd,ext]).astype(int);rows=[]
for i in witness:
 i=int(i);w0=s0.winding(Q0[i]);w1=s1.winding(Q1[i]);rows.append({'sample':i,'fixed':bool(fix[i]),'sourceMm':Q0[i].tolist(),'posedMm':Q1[i].tolist(),'restDistanceMm':float(p0[i]),'poseDistanceMm':float(p1[i]),'restWinding':w0,'poseWinding':w1,'nearestTrapFace':int(f1[i]),'nearestTrapFaceFixedCount':int(TC0[TF[f1[i]]].sum()),'additionalDepthMm':float(delta[i])})
validClosed=all(topo[k]['boundaryEdges']==0 and topo[k]['nonmanifoldEdges']==0 for k in ['trapRest','trapPose'])
summary={'scope':'Actual stock levator sampled against precise trapezius; signed depth is valid as a volume claim only when closed and winding agrees. No release qualification.','topology':topo,'closedTrap':validClosed,'samples':len(Q0),'newDepthOver.1':len(bad),'newDepthOver.1FixedLevator':int(fix[bad].sum()),'maxAdditionalDepthMm':float(max(delta.max(),0)),'maxPoseDepthMm':float(b.max()),'maxSourceDepthMm':float(a.max()),'nearestTrapFixedTriangleForWorse':int(TC0[TF[f1[bad]]].all(1).sum()),'witnessCount':len(rows),'poseWindingAgree':sum(((abs(x['poseWinding'])>.5)==(x['poseDistanceMm']<0))for x in rows),'restWindingAgree':sum(((abs(x['restWinding'])>.5)==(x['restDistanceMm']<0))for x in rows),'witnesses':rows,'releaseReady':False}
print('TRAP_LEV_DEPTH',json.dumps({k:v for k,v in summary.items()if k!='witnesses'}),flush=True)
(O/'receipt.json').write_text(json.dumps(summary,indent=2))
np.savez_compressed(O/'depth-diagnostic.npz',sourceMm=Q0,posedMm=Q1,restSigned=p0,poseSigned=p1,nearestTrapFace=f1,fixedLevator=fix,trapRestMm=T,trapPoseMm=TY,trapFaces=TF,trapFixed=TC0,levatorRestMm=L,levatorPoseMm=LY,levatorFaces=LF,levatorFixed=LC)
