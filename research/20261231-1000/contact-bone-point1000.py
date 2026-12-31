"""Point-level necessary check of actual 90-degree component chart surfaces
against all 82 original bones. Additional depth relative to exact source
vertex; confirms deepest adverse witnesses with independent enclosed and
nearest-cell search. A point-only diagnostic is not full triangle clearance."""
from pathlib import Path
import json,gzip,re,hashlib,numpy as np,vtk
from scipy.spatial.transform import Rotation as R
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));AT=Path('/tmp/atlas0530')
def rd(k):
 q=M['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
X=rd('sourceFloat32').astype(float)/S;labels=np.load('research/20261229-2330/native-lat-source2330.npz')['labels'];ids=rd('sourceIndex')[rd('pins')]
D=Path('../grid1000');chosen=json.load(open('research/20261231-1000/contact-selected90-material1000.json'));V={}
for r in chosen['rows']:
 b=(D/f'contact-combined90-{r["mode"]}.f32').read_bytes();assert H(b)==r['combinedPositionSHA'];V[r['mode']]=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/S
sr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));assert sr['allPassed'];pose=next(p['meta']['bones']for p in sr['poses']if p['angle']==90)
atlas=json.load(open('research/20261230-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
def back(z,k):
 if k not in pose:return z
 r=pose[k];return R.from_quat(r['q']).inv().apply(z-np.array(r['p'])/S)+np.array(r['rest'])/S
def points(v):
 q=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));q.SetPoints(pt);return q
def depth(di,z,lo,hi):
 out=np.zeros(len(z));sel=np.flatnonzero(((z>=lo)&(z<=hi)).all(1))
 if len(sel):
  u=vtk.vtkDoubleArray();u.SetNumberOfTuples(len(sel));di.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(z[sel]),deep=False),u);out[sel]=np.maximum(-vtk_to_numpy(u),0)
 return out
rows=[]
for k,fn in bones.items():
 b=(AT/fn).read_bytes();r=idx[fn[:-4]];assert H(b)==r['sha256']
 s=vtk.vtkSTLReader();s.SetFileName(str(AT/fn));s.Update();p=vtk.vtkPolyData();p.DeepCopy(s.GetOutput());v=vtk_to_numpy(p.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];p.SetPoints(points(v).GetPoints());assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(p)
 di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p);lo=v.min(0);hi=v.max(0);d0=depth(di,X,lo,hi)
 for m,z in V.items():
  q=back(z,k);d=depth(di,q,lo,hi);e=d-d0;bad=e>.1
  if not bad.any():continue
  j=int(np.argmax(e));w=q[j:j+1];inside=vtk.vtkSelectEnclosedPoints();inside.SetInputData(points(w));inside.SetSurfaceData(p);inside.SetTolerance(1e-9);inside.CheckSurfaceOn();inside.Update();inside1=bool(vtk_to_numpy(inside.GetOutput().GetPointData().GetArray('SelectedPoints'))[0]);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();nearest=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);ds=vtk.reference(0.);loc.FindClosestPoint(q[j],nearest,cell,sub,ds)
  rows.append({'bone':k,'mode':m,'adverseOriginalVertices':int(bad.sum()),'maxAdditionalMm':float(e[j]),'sourceDepthMm':float(d0[j]),'poseDepthMm':float(d[j]),'worstVertex':j,'worstComponent':int(labels[j]),'independentInside':inside1,'independentNearestMm':float(ds)**.5,'ownerAdverseCount':int(bad[ids].sum()),'perComponent':{str(i):int((bad&(labels==i)).sum())for i in np.unique(labels)if (bad&(labels==i)).any()}})
 print(k,len(rows),flush=True)
q={'scope':__doc__,'angle':90,'all82BonesChecked':True,'rows':rows,'summary':[{ 'mode':m,'adverseBoneVertexPairs':sum(x['adverseOriginalVertices']for x in rows if x['mode']==m),'maxAdditionalMm':max((x['maxAdditionalMm']for x in rows if x['mode']==m),default=0),'bonesWithAdverse':sum(x['mode']==m for x in rows)}for m in V],'releaseReady':False};Path('research/20261231-1000/contact-bone-point1000.json').write_text(json.dumps(q,indent=2));print(q['summary'])
