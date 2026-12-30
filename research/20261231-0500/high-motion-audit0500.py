"""Critical high-angle movement audit: compare source and actual vertex
motion for all five shared-field muscles and source scapula/vertebral
proximity. Exact source owner masks unchanged. Nearby source geometry
is a modeled attachment hypothesis, not medical attachment proof."""
from pathlib import Path
import numpy as np,json,hashlib,re,gzip,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
D=Path('work0330');R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0500/results');P=Path('work0430/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1);rig=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(q['bones']for q in rig['stockFrames']if q['angle']==135 and q['yaw']==315);rigb=rig['scapula'];rot=Rotation.from_quat(rigb['q']);tr=lambda x:rot.apply(x-np.array(rigb['rest'])/S)+np.array(rigb['p'])/S
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={q['id']:q for q in atlas['verified']};bone={'scapula':'FMA13395.stl'};bone.update({q['id']:q['file']for q in man if re.match('^[CT][0-9]+$',q['id'])})
def surf(fn):
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ids[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();b=r.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b);return b,di,v.min(0),v.max(0)
bs={k:surf(fn)for k,fn in bone.items()};keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];rows=[];targets={}
def quant(v):
 return np.quantile(v,[0,.1,.5,.9,1]).tolist()if len(v)else[]
for k in keys:
 X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4');stock=np.fromfile(R.parent/f'{k}-135.f32','<f4').reshape(-1,3).astype(float)/S;A=tr(X);base=(1-w[:,None])*X+w[:,None]*A
 dist=np.full(len(X),np.inf);trunk=np.full(len(X),np.inf)
 for name,(b,di,lo,hi)in bs.items():
  m=((X>=lo-8)&(X<=hi+8)).all(1);d=np.full(len(X),np.inf);d[m]=np.abs([di.EvaluateFunction(x)for x in X[m]])
  if name=='scapula':dist=d
  else:trunk=np.minimum(trunk,d)
 # classify only unambiguous near scap source region excluding source fixed
 # trunk and within 2 mm of spine. These are separate soft hypotheses.
 target=(dist<=2)&(trunk>2)&(w>0);targets[k]=np.flatnonzero(target).tolist()
 row={'muscle':k,'vertices':len(X),'exactTrunkPins':int((w==0).sum()),'exactScapPins':int((w==1).sum()),'nearScapSourceCounts':{str(v):int(((dist<=v)&(trunk>2)&(w>0)).sum())for v in (.5,1,2,3,5)},'nearScapSourceWeightQ':quant(w[target]),'nearScapSourceRigidMotionMm':quant(N(A-X)[target]),'targets':int(target.sum()),'modes':[]}
 for tag,Y in [('stock',stock),('base',base),('common135',np.fromfile(P/f'{k}-high-x-0-0.25-0.5-135.f32','<f4').reshape(-1,3).astype(float)/S),('optimized135',np.fromfile(P/f'{k}-high-opt-main-135.f32','<f4').reshape(-1,3).astype(float)/S)]:
  mov=N(Y-X);b1=Y-base;dA=N(Y-A);q={'mode':tag,'exactStationaryVertices':int((mov==0).sum()),'movingAbovePoint01':int((mov>.01).sum()),'movingAbove1mm':int((mov>1).sum()),'motionMm':quant(mov),'nearScapMotionMm':quant(mov[target]),'nearScapRigidTargetErrorMm':quant(dA[target]),'nearScapWeightedBaseErrorMm':quant(N(b1)[target]),'nearScapMovingAbovePoint01':int((mov[target]>.01).sum())};row['modes'].append(q)
 rows.append(row);print(k,'targets',row['targets'],'weightQ',row['nearScapSourceWeightQ'],[(q['mode'],q['movingAbovePoint01'],q['nearScapMotionMm'],q['nearScapRigidTargetErrorMm'])for q in row['modes']],flush=True)
(O/'high-motion-audit0500.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'softSourceScapulaTargetIDs':targets,'releaseReady':False},indent=2))
