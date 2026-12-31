"""Diagnostic distance of released 38 uncertain scapular owner points to
actual scapular surface. Merely releasing a restraint is not proof of sliding
contact. A geometric distance here does not establish anatomical attachment."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));D=Path('../grid1000')
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
allpins=rd('sourceIndex')[rd('pins')];o=rd('owners');I=allpins[o==1];assert len(I)==38
X0=rd('sourceFloat32');X=X0[I].astype(float)/S;labels=np.load('research/20261229-2330/native-lat-source2330.npz')['labels']
a=json.load(open('research/20261230-0330/atlas-receipt0330.json'));r=next(x for x in a['verified']if x['id']=='FMA13395');p=Path('/tmp/atlas0530/FMA13395.stl');assert H(p.read_bytes())==r['sha256']
reader=vtk.vtkSTLReader();reader.SetFileName(str(p));reader.Update();poly=vtk.vtkPolyData();poly.DeepCopy(reader.GetOutput());v=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(v,deep=True));poly.SetPoints(pt);assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(poly);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(poly);loc.BuildLocator();di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly)
sr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));r=next(x['meta']['bones']['scapula']for x in sr['poses']if x['angle']==90)
def back(x):return Rotation.from_quat(r['q']).inv().apply(x-np.array(r['p'])/S)+np.array(r['rest'])/S
def query(z):
 rows=[]
 for x in z:
  near=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d=vtk.reference(0.);loc.FindClosestPoint(x,near,cell,sub,d);d=float(d)**.5;s=float(di.EvaluateFunction(x));assert abs(abs(s)-d)<1e-7;rows.append((d,s,int(cell)))
 return rows
base=query(X);fixed=np.fromfile(D/'combined90-fixed.f32','<f4').reshape(-1,3)[I].astype(float)/S;rows=[]
for var,fn,pre in [('guarded','guarded-selected90-material1000.json','guarded-combined90')]:
 for q in json.load(open('research/20261231-1000/'+fn))['rows']:
  m=q['mode'];b=(D/f'{pre}-{m}.f32').read_bytes();assert H(b)==q['combinedPositionSHA'];V=np.frombuffer(b,'<f4').reshape(-1,3)[I].astype(float)/S;z=back(V);res=query(z);ds=np.array([r[0]for r in res]);before=np.array([r[0]for r in base])
  rows.append({'mode':m,'variant':var,'points':len(I),'minDistanceMm':float(ds.min()),'medianDistanceMm':float(np.median(ds)),'maxDistanceMm':float(ds.max()),'maxDistanceChangeMm':float(np.max(ds-before)),'over1Mm':int((ds>1).sum()),'actualAdditionalPenetrationMaxMm':float(np.max(np.maximum(-np.array([v[1]for v in res]),0)-np.maximum(-np.array([v[1]for v in base]),0))),'actualAdditionalPenetrationViolations':int(np.sum((np.maximum(-np.array([v[1]for v in res]),0)-np.maximum(-np.array([v[1]for v in base]),0))>.1)),'maxMotionVsFixedMm':float(np.linalg.norm(V-fixed,axis=1).max()),'medianMotionVsFixedMm':float(np.median(np.linalg.norm(V-fixed,axis=1))),'perComponent':[{ 'component':int(c),'count':int((labels[I]==c).sum()),'medianMm':float(np.median(ds[labels[I]==c])),'maxMm':float(ds[labels[I]==c].max())}for c in np.unique(labels[I])],'details':[{'pin':int(i),'sourceDistanceMm':u[0],'poseDistanceMm':d[0],'poseSignedMm':d[1],'sourceTriangle':u[2],'poseNearestTriangle':d[2]}for i,u,d in zip(I,base,res)]})
q={'scope':__doc__,'angle':90,'rows':rows,'releaseReady':False};Path('research/20261231-1000/guarded-sliding-distance1000.json').write_text(json.dumps(q,indent=2));print([{k:v for k,v in x.items()if k!='details'}for x in rows])
