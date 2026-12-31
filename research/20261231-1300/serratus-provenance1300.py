"""Raw atlas source geometric proximity and stock endpoint-proxy audit.
Scapular proximity is not histological attachment, no new owner assignment.
Compare raw source points to closed scapular/rest rib surfaces and measure
their stock guide / separate chart displacement relative to rigid scapular
motion at the matched 90° stock pose. This is educational-model diagnostic."""
from pathlib import Path
import numpy as np,json,hashlib,re,gzip,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
from scipy.spatial.transform import Rotation
P=Path('../grid1300/serratus');O=Path('../grid1300');r=json.load(open(P/'receipt.json'));S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
def rd(k,dtype,shape):
 q=r['files'][k];b=(P/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,dtype).reshape(shape)
X0=rd('sourceWorld','<f8',(-1,3));X=X0/S;parent=rd('rawMaterialVertexToStock','<u4',(-1,));w=rd('stockWeights','<f4',(-1,))[parent];guide=rd('guideWorld','<f8',(-1,3))/S;proxy=rd('proxyStatic','u1',(-1,)).astype(bool);guide[proxy]=X[proxy]
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']}
html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl'};bones.update({x['id']:x['file']for x in mm if x['id'].startswith('R')and x['id'][1:].isdigit()})
def surface(fn):
 path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==idx[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(path));rd.Update();poly=vtk.vtkPolyData();poly.DeepCopy(rd.GetOutput());v=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));poly.SetPoints(pts);assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(poly);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly);return di,v
def signed(di,x):
 a=vtk.vtkDoubleArray();a.SetNumberOfTuples(len(x));di.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(x),deep=False),a);return vtk_to_numpy(a).copy()
sc,sv=surface(bones['scapula']);D=signed(sc,X);rib=np.full(len(X),np.inf);rb=np.full(len(X),'',dtype='U8')
for k,fn in bones.items():
 if k=='scapula':continue
 di,v=surface(fn);lo=v.min(0)-12;hi=v.max(0)+12;sel=np.flatnonzero(np.all((X>=lo)&(X<=hi),1));d=np.abs(signed(di,X[sel]));ok=d<rib[sel];rib[sel[ok]]=d[ok];rb[sel[ok]]=k
rig=next(x['meta']['bones']for x in json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'))['poses']if x['angle']==90)['scapula'];target=Rotation.from_quat(rig['q']).apply(X-np.asarray(rig['rest'])/S)+np.asarray(rig['p'])/S;chart=np.load(O/'serratus-static-chart-h12.npz')['position'].astype(float)/S
rows=[]
for thresh in [.1,.5,1.,2.,5.,10.]:
 sel=np.abs(D)<=thresh;near=sel&(np.abs(D)<rib)
 for label,a in [('nearScapula',sel),('closerScapulaThanRightRibs',near)]:
  if not a.any():rows.append({'thresholdMm':thresh,'set':label,'count':0});continue
  q=lambda x:np.quantile(x,[0,.5,.9,1]).tolist()
  rows.append({'thresholdMm':thresh,'set':label,'count':int(a.sum()),'existingStaticProxy':int((a&proxy).sum()),'weightQuantiles':q(w[a]),'sourceAbsScapulaMm':q(abs(D[a])),'sourcePenetratingOver0.1Mm':int((a&(D<-.1)).sum()),'stockGuideErrorToRigidScapulaMm':q(np.linalg.norm(guide[a]-target[a],axis=1)),'separateChartErrorToRigidScapulaMm':q(np.linalg.norm(chart[a]-target[a],axis=1)),'stockGuideMoveMm':q(np.linalg.norm(guide[a]-X[a],axis=1))})
out={'scope':__doc__,'sourceSHA':r['sourceSHA'],'rawVertices':len(X),'rows':rows,'releaseReady':False};(O/'serratus-provenance1300.json').write_text(json.dumps(out,indent=2));print(rows,flush=True)
