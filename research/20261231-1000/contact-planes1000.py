"""Diagnostic fixed tangent planes from actual 90-degree component chart surfaces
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
D=Path('../grid1000');chosen=json.load(open('research/20261231-1000/selected90-component-material1000.json'));V={}
for r in chosen['rows']:
 b=(D/f'combined90-{r["mode"]}.f32').read_bytes();assert H(b)==r['combinedPositionSHA'];V[r['mode']]=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/S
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
# Tangent-plane diagnostic: targets at .08 added depth reserve, near witnesses
# within .35mm of target. Actual nonlinear bone check remains independent.
out={m:[]for m in V};counts=[]
for k,fn in bones.items():
 b=(AT/fn).read_bytes();r=idx[fn[:-4]];assert H(b)==r['sha256']
 sel0=((X>=-1e20)&(X<=1e20)).all(1)
 reader=vtk.vtkSTLReader();reader.SetFileName(str(AT/fn));reader.Update();p=vtk.vtkPolyData();p.DeepCopy(reader.GetOutput());v=vtk_to_numpy(p.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];p.SetPoints(points(v).GetPoints());assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(p)
 di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p);lo=v.min(0);hi=v.max(0);d0=depth(di,X,lo,hi)
 rot=R.from_quat(pose[k]['q']) if k in pose else R.identity()
 for m,z in V.items():
  q=back(z,k);sel=np.flatnonzero(((q>=lo-.5)&(q<=hi+.5)).all(1))
  if not len(sel):continue
  d=vtk.vtkDoubleArray();d.SetNumberOfTuples(len(sel));di.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(q[sel]),deep=False),d);sd=vtk_to_numpy(d).copy();target=-d0[sel]-.08
  keep=sd<target+.35;sel=sel[keep];sd=sd[keep];target=target[keep]
  if not len(sel):continue
  G=[];J=[];rhs=[];B=[]
  for i,v0,t0 in zip(sel,sd,target):
   grad=[0.,0.,0.];di.EvaluateGradient(q[i],grad);grad=np.asarray(grad);norm=np.linalg.norm(grad)
   if norm<1e-8:continue
   nw=rot.apply(grad/norm);G.append(nw);J.append(i);rhs.append(float(nw@z[i]+(t0-v0)/norm));B.append(k)
  if J:out[m].append((np.asarray(J),np.asarray(G),np.asarray(rhs),np.asarray(B)));counts.append({'bone':k,'mode':m,'planes':len(J),'adverseAtSeed':int((sd<target-.02).sum())})
 print(k,'plane rows',len(counts),flush=True)
for m,list0 in out.items():
 I,G,Q,B=[np.concatenate([x[k]for x in list0])for k in range(4)];p=D/f'contact-planes90-{m}.npz';np.savez_compressed(p,indices=I,normal=G,rhs=Q,bone=B)
 print(m,len(I),H(p.read_bytes()),flush=True)
Path('research/20261231-1000/contact-plane-summary1000.json').write_text(json.dumps({'scope':'Fixed tangent plane sampled from rejected geometry, actual clearance NOT certified by these planes; no reuse of rejected shape as initial field.','counts':counts,'releaseReady':False},indent=2))
