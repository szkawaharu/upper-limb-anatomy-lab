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
W=P('test-results/v077-trap-levator-iterate-body1500');W.mkdir(parents=True,exist_ok=True)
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
# Exact final accepted static local candidate, independently compare every
# other muscle against baseline closed precise trapezius rather than accepting
# a single levator metric. Source overlap and actual baseline kept separately.
T,TF,TY,TC0=regs['v59TrapUpper'];U=next(x.parent for x in P('/tmp/iterate1500').rglob('receipt.json'));re=J(U/'receipt.json');row=re['last'];p=U/row['name'];assert H(p.read_bytes())==row['sha256'];q=np.load(p);Y=q['positionsMm'];assert np.array_equal(q['faces'],TF) and np.array_equal(Y[TC0],TY[TC0]);assert topology(Y,TF)['boundaryEdges']==0 and topology(Y,TF)['nonmanifoldEdges']==0
s0=Surface(T,TF);s1=Surface(TY,TF);s2=Surface(Y,TF)
rows=[]
for k,(X,F,Z,C) in regs.items():
 if k=='v59TrapUpper':continue
 Q0,fix,_=samples(X,F,C);Q1,fix2,_=samples(Z,F,C);assert np.array_equal(fix,fix2)
 # Broad phase relative to entire closed object's bounding box. A point
 # outside all three boxes cannot have positive depth in any.
 m=((Q0>=T.min(0))&(Q0<=T.max(0))).all(1)|((Q1>=TY.min(0))&(Q1<=TY.max(0))).all(1)|((Q1>=Y.min(0))&(Q1<=Y.max(0))).all(1)
 q0=Q0[m];q1=Q1[m];pinMask=fix[m]
 if len(q0):
  a=np.maximum(-s0.distance(q0)[0],0);b=np.maximum(-s1.distance(q1)[0],0);c=np.maximum(-s2.distance(q1)[0],0)
  delta=c-b;extra=c-a;oldExtra=b-a
  j=int(np.argmax(delta));point=q1[j];wd=[s1.winding(point),s2.winding(point)];row={'muscle':k,'allSamples':len(Q0),'nearSamples':len(q0),'baselineExtraOver.1':int((oldExtra>.1).sum()),'candidateExtraOver.1':int((extra>.1).sum()),'newWorseOver.1':int((delta>.1).sum()),'newWorseFixedOver.1':int(((delta>.1)&pinMask).sum()),'maxWorseMm':float(max(delta.max(),0)),'maxBaselineExtraMm':float(max(oldExtra.max(),0)),'maxCandidateExtraMm':float(max(extra.max(),0)),'worstWindingAgreement':bool((abs(wd[0])>.5)==(b[j]>0) and (abs(wd[1])>.5)==(c[j]>0))}
 else:row={'muscle':k,'allSamples':len(Q0),'nearSamples':0,'newWorseOver.1':0,'maxWorseMm':0,'baselineExtraOver.1':0,'candidateExtraOver.1':0}
 rows.append(row);print('ITERATE_TRAP_BODY',json.dumps(row),flush=True)
 (W/'receipt.json').write_text(json.dumps({'scope':'Closed trapezius signed depth against actual same 16 muscles. Not a self-intersection, bone, continuous, or release test.','candidate':re['last'],'bodyRows':rows,'releaseReady':False},indent=2))
assert len(rows)==16
summary={'bodyMuscles':len(rows),'samples':sum(x['allSamples']for x in rows),'nearSamples':sum(x['nearSamples']for x in rows),'newWorseOver.1':sum(x['newWorseOver.1']for x in rows),'maxWorseMm':max(x['maxWorseMm']for x in rows),'baselineExtraOver.1':sum(x['baselineExtraOver.1']for x in rows),'candidateExtraOver.1':sum(x['candidateExtraOver.1']for x in rows)}
print('ITERATE_TRAP_BODY_SUMMARY',json.dumps(summary),flush=True)
