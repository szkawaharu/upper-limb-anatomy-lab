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
W=P('test-results/v077-trap-intersection-witness1530');W.mkdir(parents=True,exist_ok=True)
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

# Exact new triangle-pair diagnostic: determine whether the new pair is a
# relocated interface inside an already occupied region, or genuinely enters
# a previously exterior region. Pair identity criterion remains unchanged.
T,TF,TY,TC0=regs['v59TrapUpper'];L,LF,LY,LC=regs['v58Levator']
U=next(x.parent for x in P('/tmp/iterate1500').rglob('receipt.json'));re0=J(U/'receipt.json');row=re0['last'];p=U/row['name'];assert H(p.read_bytes())==row['sha256'];q=np.load(p);Y=q['positionsMm'];assert np.array_equal(q['faces'],TF) and np.array_equal(Y[TC0],TY[TC0])
V=next(x.parent for x in P('/tmp/pair1530').rglob('receipt.json'));pr=J(V/'receipt.json');row=next(x for x in pr['rows']if x['muscle']=='v58Levator');pairs=np.asarray(row['newIntersectionPairs'],int);assert len(pairs)==1783
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
old=enumerate_pairs(TY[TF],LY[LF]);assert len(old[0])==1941
def bary(p,t):
 v=(t[1:]-t[0]).T;z=np.linalg.lstsq(v,p-t[0],rcond=None)[0];return np.r_[1-z.sum(),z]
def edge_against(A,B):
 n=np.cross(B[1]-B[0],B[2]-B[0]);nn=N(n)
 if nn==0:return []
 n=n/nn;d=(A-B[0])@n;out=[]
 for i,j in [(0,1),(1,2),(2,0)]:
  if abs(d[i])<=1e-8:
   z=bary(A[i],B)
   if min(z)>=-1e-7 and max(z)<=1+1e-7:out.append(A[i])
  if d[i]*d[j]<0:
   x=A[i]+d[i]/(d[i]-d[j])*(A[j]-A[i]);z=bary(x,B)
   if min(z)>=-1e-7 and max(z)<=1+1e-7:out.append(x)
 return out
p0=[];p1=[];ids=[];lens=[];uncertain=[]
for i,j in pairs:
 A=Y[TF[i]];B=LY[LF[j]];pts=edge_against(A,B)+edge_against(B,A)
 if not pts:uncertain.append([int(i),int(j)]);continue
 pts=np.asarray(pts);m=np.argmax(N(pts[:,None]-pts[None,:]));a,b=np.unravel_index(m,(len(pts),len(pts)));q1=pts[a][None]+np.linspace(0,1,5)[:,None]*(pts[b]-pts[a]);ls=float(N(pts[b]-pts[a]))
 # Check exact paired triangles in both barycentric charts and source
 # correspondence, not approximate closest projected points.
 u=np.array([bary(x,B)for x in q1]);v=np.array([bary(x,A)for x in q1])
 if np.max(N(u@B-q1))>1e-6 or np.max(N(v@A-q1))>1e-6 or min(u.min(),v.min())< -1e-6:uncertain.append([int(i),int(j)]);continue
 p1.extend(q1);p0.extend(u@L[LF[j]]);ids.append([int(i),int(j)]);lens.append(ls)
p0=np.asarray(p0);p1=np.asarray(p1);ids=np.asarray(ids,int)
d0=Surface(T,TF).distance(p0)[0].reshape(-1,5);d1=Surface(TY,TF).distance(p1)[0].reshape(-1,5);d2=Surface(Y,TF).distance(p1)[0].reshape(-1,5)
assert np.max(np.abs(d2))<1e-5
oldT=set(a for a,b in old[0]);oldL=set(b for a,b in old[0]);newT=set(pairs[:,0]);newL=set(pairs[:,1])
def area(V,F,ids):
 a=V[F[list(ids)]];return float(N(np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0])).sum()/2)
sourceNear=(d0<=.1).all(1);oldInside=(d1<=0).all(1);outside=(d1>.1).any(1);outsideSource=(d0>.1).any(1)
summary={'newPairs':len(pairs),'resolvedWitnesses':len(ids),'unresolvedWitnesses':len(uncertain),'candidateMaxAbsoluteBoundaryErrorMm':float(abs(d2).max()),'all5InsideBaseline':int(oldInside.sum()),'all5BaselineWithin.1':int((d1<=.1).all(1).sum()),'anyOutsideBaseline.1':int(outside.sum()),'anyOutsideSource.1':int(outsideSource.sum()),'allSourceWithin.1':int(sourceNear.sum()),'baselineSignedRangeMm':[float(d1.min()),float(d1.max())],'sourceSignedRangeMm':[float(d0.min()),float(d0.max())],'oldTrapFaces':len(oldT),'newTrapFaces':len(newT),'newTrapFacesNotOld':len(newT-oldT),'oldLevatorFaces':len(oldL),'newLevatorFaces':len(newL),'newLevatorFacesNotOld':len(newL-oldL),'oldLevatorFaceAreaMm2':area(LY,LF,oldL),'newLevatorFaceAreaMm2':area(LY,LF,newL),'newLevatorFaceAreaNotOldMm2':area(LY,LF,newL-oldL),'newLineTotalMm':float(sum(lens))}
print('TRAP_NEW_PAIR_WITNESS',json.dumps(summary),flush=True)
(W/'receipt.json').write_text(json.dumps({'scope':'Exact new pair line sample diagnostics. No acceptance or rule relaxation.','summary':summary,'unresolved':uncertain,'releaseReady':False},indent=2))
np.savez_compressed(W/'witnesses.npz',pairs=ids,sourcePointsMm=p0,posedPointsMm=p1,sourceSigned=d0,baselineSigned=d1,candidateSigned=d2,lengthsMm=np.asarray(lens))
