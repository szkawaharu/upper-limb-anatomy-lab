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
W=P('test-results/v077-scapula-strip-1530');W.mkdir(parents=True,exist_ok=True)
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


from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray,vtk_to_numpy
# Selected actual rendered red bone-class pixels (5px grid, interior mask);
# camera + exact prior precise 90 geometry are the same as original viewer.
D=next(x.parent for x in P('/tmp/bonevisual1530').rglob('receipt.json'));rec=J(D/'receipt.json');frame=next(x for x in rec['frames']if x['view']=='posterior-close'and x['mode']=='all')
assert rec['complete'] and frame['a']['bones']==pin['bones'];cam=frame['a']['camera'];assert cam=={'yaw':0,'pitch':.075,'target':[.8,1.61,-.21],'zoom':.75,'w':740,'h':620}
pixels=np.array([[315,45],[320,45],[290,50],[295,50],[300,50],[305,50],[310,50],[315,50],[320,50],[325,50],[330,50],[335,50],[285,55],[290,55],[295,55],[305,55],[310,55],[340,55],[345,55],[350,55],[285,60],[290,60],[295,60],[300,60],[340,60],[345,60],[350,60],[355,60],[285,65],[290,65],[340,65],[345,65],[350,65],[355,65],[360,65],[345,70],[350,70],[355,70],[360,70],[365,70],[370,70],[345,75],[350,75],[355,75],[360,75],[365,75],[370,75],[345,80],[350,80],[355,80],[360,80],[365,80],[370,80],[375,80],[345,85],[350,85],[355,85],[360,85],[365,85],[370,85],[375,85],[340,90],[345,90],[350,90],[355,90],[360,90],[365,90],[370,90],[375,90],[340,95],[345,95],[350,95],[355,95],[360,95],[375,95],[380,95],[340,100],[345,100],[350,100],[355,100],[380,100],[385,100],[350,105],[355,105],[385,105],[385,110],[390,110],[390,115],[370,120],[390,120],[390,125],[390,130],[395,130],[390,135],[395,135],[400,135],[375,140],[390,140],[395,140],[375,145],[385,145],[390,145],[395,145],[400,145],[380,150],[385,150],[390,150],[395,150],[400,150],[375,155],[380,155],[385,155],[390,155],[380,160],[385,160],[390,160],[380,165],[385,165],[380,170]],int)
from PIL import Image
rgb=np.asarray(Image.open(D/'posterior-close-all-bones.png').convert('RGB'))
assert all((rgb[y,x,0]>45 and rgb[y,x,1]<=12 and rgb[y,x,2]<=12)for x,y in pixels)
def surface(X,F):
 pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));cells=vtk.vtkCellArray();conn=np.ascontiguousarray(np.c_[np.full(len(F),3),F].astype(np.int64)).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(conn,deep=True));poly=vtk.vtkPolyData();poly.SetPoints(pts);poly.SetPolys(cells)
 loc=vtk.vtkStaticCellLocator();loc.SetDataSet(poly);loc.BuildLocator();return poly,loc
AT=P('/tmp/upper-limb-atlas');reader=vtk.vtkSTLReader();reader.SetFileName(str(AT/'FMA13395.stl'));reader.Update();poly=reader.GetOutput()
v=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.70/s+v[:,2]-1341,v[:,1]+72+.08/s]
F=np.array([[poly.GetCell(i).GetPointId(j)for j in range(3)]for i in range(poly.GetNumberOfCells())],int)
b=pin['bones']['scapula'];Q=(Rotation.from_quat(b['q']).apply(V*s-np.array(b['rest']))+b['p'])/s
_,loc=surface(Q,F)
yaw,pitch=cam['yaw'],cam['pitch'];target=np.array(cam['target']);eye=target+18*np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)]);n=(eye-target)/N(eye-target);rt=np.cross([0,1,0],n);rt/=N(rt);up=np.cross(n,rt)
w,h=cam['w'],cam['h'];span=cam['zoom'];P0=[];P1=[];valid=[];cellIds=[]
for x,y in pixels:
 q0=(eye+((x+.5)/w-.5)*span*w/h*rt+(.5-(y+.5)/h)*span*up)/s;q1=q0-100/s*n
 t=vtk.reference(0.);z=[0.,0.,0.];pcoords=[0.,0.,0.];sub=vtk.reference(0);cell=vtk.reference(0)
 found=loc.IntersectWithLine(q0,q1,1e-7,t,z,pcoords,sub,cell)
 if not found:continue
 P1.append(z);src= (Rotation.from_quat(b['q']).inv().apply(np.array(z)*s-b['p'])+b['rest'])/s;P0.append(src);valid.append([int(x),int(y)]);cellIds.append(int(cell))
P0=np.array(P0);P1=np.array(P1);assert len(P0)>=.95*len(pixels)
def nearest(loc,points):
 d=[]
 for x in points:
  y=[0.,0.,0.];ci=vtk.reference(0);sid=vtk.reference(0);ds=vtk.reference(0.);loc.FindClosestPoint(x,y,ci,sid,ds);d.append(float(ds)**.5)
 return np.array(d)
rows=[];dist0=[];dist1=[];names=[]
for k,(X,G,Y,c) in regs.items():
 _,a=surface(X,G);_,b1=surface(Y,G)
 d0=nearest(a,P0);d1=nearest(b1,P1);dist0.append(d0);dist1.append(d1);names.append(k)
 row={'muscle':k,'sourceWithin2Mm':int((d0<=2).sum()),'sourceWithin5Mm':int((d0<=5).sum()),'posedWithin2Mm':int((d1<=2).sum()),'posedWithin5Mm':int((d1<=5).sum()),'sourceNearPoseFar':int(((d0<=2)&(d1>5)).sum()),'sourceMinMm':float(d0.min()),'poseMinMm':float(d1.min())}
 rows.append(row);print('SCAP_STRIP_SOURCE_MUSCLE',json.dumps(row),flush=True)
d0=np.stack(dist0,1);d1=np.stack(dist1,1);a=d0.argmin(1);b1=d1.argmin(1);u=d0.min(1);v=d1.min(1)
summary={'raySamples':len(pixels),'actualScapulaHit':len(valid),'sourceBoneFaceCount':len(set(cellIds)),'sourceBoundsMm':[P0.min(0).tolist(),P0.max(0).tolist()],'poseBoundsMm':[P1.min(0).tolist(),P1.max(0).tolist()],'sourceNearestCounts':{k:int((a==j).sum())for j,k in enumerate(names)},'poseNearestCounts':{k:int((b1==j).sum())for j,k in enumerate(names)},'nearestSourceDistanceQuantilesMm':np.quantile(u,[0,.1,.5,.9,1]).tolist(),'nearestPoseDistanceQuantilesMm':np.quantile(v,[0,.1,.5,.9,1]).tolist(),'sourceWithin2PoseOver5':int(((u<=2)&(v>5)).sum()),'sourceAlreadyOver5':int((u>5).sum())}
print('SCAP_STRIP_SOURCE_SUMMARY',json.dumps(summary),flush=True)
(W/'receipt.json').write_text(json.dumps({'scope':'Actual visible bone sample ray registration and nearest muscle surface distances. Bone visibility alone is not anatomical incorrectness; no coverage or attachment modification.','summary':summary,'rows':rows,'releaseReady':False},indent=2))
