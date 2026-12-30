"""Independent all-82 bone signed-depth sample check at actual measured rig
angles, stock vs previous moving chart vs local candidate. Original vertex,
edge midpoint, face centroid IDs identical. Counts not continuous contact."""
from pathlib import Path
import numpy as np,json,hashlib,re,sys,gzip,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
D=Path('work0330');R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0630/results');old=Path('work0500/results');k,tag,a=sys.argv[1],sys.argv[2],int(sys.argv[3]);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);root=R.parent if a>=135 else Path('/tmp/stock-trap0330')
Y=[np.fromfile(p,'<f4').reshape(-1,3).astype(float)/S for p in (root/f'{k}-{a}.f32',root/f'{k}-{a}.f32',O/f'{k}-{tag}-{a}.f32')]
def samples(V):
 E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);return np.concatenate([V,V[E].mean(1),V[F].mean(1)])
x=samples(X);ys=[samples(v)for v in Y];rr=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(q['bones']for q in rr['stockFrames']if q['angle']==a and q['yaw']==315);identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={z['id']:z for z in atlas['verified']};B={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};B.update({z['id']:z['file']for z in man});assert len(B)==82
rows=[]
for name,fn in B.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ids[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();b=r.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];lo=v.min(0);hi=v.max(0);q=rig.get(name,identity);rot=Rotation.from_quat(q['q']);off=np.array(q['p'])/S;rest=np.array(q['rest'])/S;back=[rot.inv().apply(z-off)+rest for z in ys];m=[((z>=lo)&(z<=hi)).all(1)for z in back];ix=np.flatnonzero(np.logical_or.reduce(m))
 if not len(ix):continue
 b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();ed=vtk.vtkFeatureEdges();ed.SetInputData(b);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0;row={'bone':name,'closed':bool(closed),'activeCounts':[int(v.sum())for v in m]}
 if closed:
  sd=vtk.vtkImplicitPolyDataDistance();sd.SetInput(b)
  def dep(z):
   r=np.zeros(len(ix));p=z[ix];sel=((p>=lo)&(p<=hi)).all(1);r[sel]=np.maximum(-np.array([sd.EvaluateFunction(v)for v in p[sel]]),0);return r
  src=dep(x);z=[dep(v)-src for v in back];b0,b1,b2=z
  row.update({'stockBad':int((b0>.1).sum()),'chartBad':int((b1>.1).sum()),'localBad':int((b2>.1).sum()),'addedVsChart':int(((b1<=.1)&(b2>.1)).sum()),'clearedVsChart':int(((b1>.1)&(b2<=.1)).sum()),'worseVsChart':int((b2>np.maximum(.1,b1)+1e-6).sum()),'maxExtrasMm':[float(v.max(initial=0))for v in z],'newBadSampleIDs':ix[(b1<=.1)&(b2>.1)].tolist(),'worseIDs':ix[b2>np.maximum(.1,b1)+1e-6].tolist(),'worseDeltasMm':(b2-np.maximum(.1,b1))[b2>np.maximum(.1,b1)+1e-6].tolist(),'worstDeltaMm':float((b2-np.maximum(.1,b1)).max(initial=0))})
 rows.append(row)
out={'scope':__doc__,'muscle':k,'tag':tag,'angle':a,'boneCount':82,'sampleCount':len(x),'rows':rows,'releaseReady':False};(O/f'{k}-{tag}-{a}-bone-delta0630.json').write_text(json.dumps(out,indent=2));print(k,a,[(r['bone'],r.get('stockBad'),r.get('chartBad'),r.get('localBad'),r.get('addedVsChart'),r.get('worseVsChart')) for r in rows if r.get('stockBad')or r.get('chartBad')or r.get('localBad')or not r['closed']],flush=True)
