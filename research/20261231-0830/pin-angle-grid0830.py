"""Direct rigid transformation of original source-verified deltoid anterior
fixed vertices, sampled default motions. No muscle fitting or owner change.
Positions use source rigid double then F32 display, source signed distance
reference. Sampled pose diagnostic, not continuous trajectory proof."""
from pathlib import Path
import numpy as np,json,vtk
from scipy.spatial.transform import Rotation as R
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
S=.00555;P=Path('/tmp/gh-composite-stock0830');O=Path('work0830/results');B=Path('work0700/results/shoulder-rig-bones');k='v60DeltAnt';X0=np.fromfile(P/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3);w=np.fromfile(P/'reference'/f'{k}-weights.bin','<f4');ids=np.flatnonzero(w==0);X=X0[ids].astype(float)/S;N=lambda x:np.linalg.norm(x,axis=-1)
rows=json.load(open('work0800/results/gh-plane-fade0800.json'))['rows'];ac=json.load(open('work0800/results/gh-ac-combined0800.json'))['rows'];ac={(q['plane'],q['angle']):q['bones']for q in ac if q['mode']=='sourceRestArc60'}
# default stock/fade and separate AC articulation using the same fade GH rotation
rows=[q for q in rows if q['landmark']=='AC' and q['mode']=='fade40_65' and q['plane'] in [0,20,40,65,90] and (q['angle']%10==0 or q['angle'] in [5,15,25,135,145,165,175,180])];print('SAMPLE',len(rows),flush=True);out=[];bone={}
for k in ['scapula','humerus']:
 V=np.fromfile(B/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(B/f'{k}-faces.u32','<u4').reshape(-1,3);p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(V,deep=True));p.SetPoints(pts);cl=vtk.vtkCellArray();cl.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));p.SetPolys(cl);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p);bone[k]=(di,V.min(0),V.max(0))
def dist(X,k):
 di,lo,hi=bone[k];lb=N(np.maximum(np.maximum(lo-X,X-hi),0));m=lb<=.1;d=lb.copy();d[m]=np.array([di.EvaluateFunction(x)for x in X[m]]);return d
def tr(V,b):return R.from_quat(b['q']).apply(V-np.array(b['rest'])/S)+np.array(b['p'])/S
def iv(V,b):return R.from_quat(b['q']).inv().apply(V-np.array(b['p'])/S)+np.array(b['rest'])/S
d0={k:dist(X,k)for k in bone}
for q in rows:
 p,e=q['plane'],q['angle'];mode0=q['bones'];modes={'stock':q['baseBones'],'fade':mode0}
 n=ac.get((p,e))
 if n:
  n=json.loads(json.dumps(n));n['humerus']['q']=mode0['humerus']['q'];modes['fadeAC']=n
 for mode,b in modes.items():
  V=(tr(X,b['clavicle'])*S).astype('<f4').astype(float)/S
  for k in bone:
   y=dist(iv(V,b[k]),k);bad=(y<-.1)&(y<d0[k]-.1);r={'plane':p,'angle':e,'mode':mode,'otherBone':k,'newWorseCount':int(bad.sum()),'maxDepthMm':float(-y[bad].min())if bad.any()else 0.,'ids':ids[bad].tolist()}
   out.append(r)
 print(p,e,[(r['mode'],r['otherBone'],r['newWorseCount'],round(r['maxDepthMm'],3))for r in out[-2*len(modes):]],flush=True)
 (O/'pin-angle-grid0830.json').write_text(json.dumps({'scope':__doc__,'rows':out,'complete':False},separators=(',',':')))
(O/'pin-angle-grid0830.json').write_text(json.dumps({'scope':__doc__,'rows':out,'complete':True,'releaseReady':False},separators=(',',':')))
