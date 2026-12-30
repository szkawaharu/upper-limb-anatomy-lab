"""All-82 bone signed source-depth sampled check on conforming mesh
(source vertex, every edge midpoint, every face centroid) compared
against same original mesh pose sampled separately. Same original source triangle identity; counts have equal
denominators; not whole triangle or continuous contact proof."""
from pathlib import Path
import numpy as np,json,hashlib,re,sys,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
D=Path('work0330');A=D/'payload';O=Path('work0530/results');R=Path('/tmp/stock-trap-high0330/reference');k=sys.argv[1];tag=sys.argv[2];S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);Y=np.fromfile(R.parent/f'{k}-135.f32','<f4').reshape(-1,3).astype(float)/S;X1=X;F1=F;Y1=np.fromfile(O/f'{k}-{tag}-135.f32','<f4').reshape(-1,3).astype(float)/S
def samples(V,F):
 E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);return np.concatenate([V,V[E].mean(1),V[F].mean(1)])
x0=samples(X,F);y0=samples(Y,F);x=samples(X1,F1);y=samples(Y1,F1);import gzip;rr=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(x['bones']for x in rr['stockFrames']if x['angle']==135 and x['yaw']==315);identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={z['id']:z for z in atlas['verified']};B={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};B.update({z['id']:z['file']for z in man});assert len(B)==82
rows=[]
for name,fn in B.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ids[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();b=r.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];lo=v.min(0);hi=v.max(0);q=rig.get(name,identity);rot=Rotation.from_quat(q['q']);off=np.array(q['p'])/S;rest=np.array(q['rest'])/S;back=lambda v:rot.inv().apply(v-off)+rest;old=back(y0);new=back(y);m0=((old>=lo)&(old<=hi)).all(1);m1=((new>=lo)&(new<=hi)).all(1)
 if not m0.any()and not m1.any():continue
 b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();ed=vtk.vtkFeatureEdges();ed.SetInputData(b);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0;row={'bone':name,'closed':bool(closed),'oldActive':int(m0.sum()),'newActive':int(m1.sum())}
 if closed:
  sd=vtk.vtkImplicitPolyDataDistance();sd.SetInput(b)
  def dep(z,ix):
   r=np.zeros(len(ix));p=z[ix];sel=((p>=lo)&(p<=hi)).all(1);r[sel]=np.maximum(-np.array([sd.EvaluateFunction(v)for v in p[sel]]),0);return r
  i0=i1=np.flatnonzero(m0|m1);a0=dep(old,i0)-dep(x0,i0);a1=dep(new,i1)-dep(x,i1);row.update({'oldBad':int((a0>.1).sum()),'newBad':int((a1>.1).sum()),'newAbovePoint1':int(((a0<=.1)&(a1>.1)).sum()),'worseVsStock':int((a1>np.maximum(.1,a0)+1e-6).sum()),'oldMaxExtraMm':float(a0.max(initial=0)),'newMaxExtraMm':float(a1.max(initial=0)),'newBadVertexIDs':i1[(a1>.1)&(i1<len(X1))].tolist()})
 rows.append(row)
res={'scope':__doc__,'muscle':k,'tag':tag,'boneCount':82,'oldSampleCount':len(x0),'newSampleCount':len(x),'rows':rows,'releaseReady':False};(O/f'{k}-{tag}-bone0430.json').write_text(json.dumps(res,indent=2));print(k,len(x0),len(x),[(r['bone'],r.get('oldBad'),r.get('newBad'))for r in rows if r.get('oldBad')or r.get('newBad')or not r['closed']],flush=True)
