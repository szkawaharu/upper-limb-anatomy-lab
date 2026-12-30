"""Static all-source vertex/edge/face sample signed bone depth screen for
original refined trap. All82 immutable atlas bones, source-relative
comparison. Nonclosed active bone unresolved. Not whole triangles or medical."""
from pathlib import Path
import numpy as np,json,hashlib,re,sys
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
D=Path('work0330');A=D/'payload';O=D/'results';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();a=int(sys.argv[1]);tag=sys.argv[2];F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);P=O/f'{tag}-{a}.f32';Y=np.fromfile(P,'<f4').reshape(-1,3).astype(float)/S;C=np.fromfile(A/'trap-owner.u8','u1');Q=np.fromfile(A/f'trap-{a}.f32','<f4').reshape(-1,3).astype(float)/S if a in (30,60) else None
E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);sample=lambda v:np.concatenate([v,v[E].mean(1),v[F].mean(1)]);X0=sample(X);Y0=sample(Y);Q0=sample(Q)if Q is not None else None;N=len(X0)
if Q is not None:assert np.array_equal(Y[C!=0],Q[C!=0]);rig=json.load(open(A/'trap-compare-manifest.json'))['rig'][str(a)]
else:
 import gzip
 r=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(x['bones']for x in r['stockFrames']if x['angle']==a and x['yaw']==315)
manifest=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in manifest['verified']};html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));boneIds={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};boneIds.update({x['id']:x['file']for x in man});assert len(boneIds)==82;identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
rows=[]
for k,fn in boneIds.items():
 path=Path('/tmp/atlas0530')/fn;data=path.read_bytes();assert H(data)==ids[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(path));r.Update();p=r.GetOutput();v=vtk_to_numpy(p.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];lo=v.min(0);hi=v.max(0);b=rig.get(k,identity);rot=Rotation.from_quat(b['q']);off=np.array(b['p'])/S;rest=np.array(b['rest'])/S;back=lambda w:rot.inv().apply(w-off)+rest
 y=back(Y0);q=back(Q0)if Q0 is not None else None;inside=lambda z:((z>=lo)&(z<=hi)).all(1);active=inside(y)|(inside(q)if q is not None else np.zeros(N,bool));idx=np.flatnonzero(active);row={'bone':k,'activeSamples':len(idx),'closed':None,'sourceRelativeBad':0,'newComparedHistorical':0,'worseComparedHistorical':0,'maxExtraMm':0.,'maxWorseMm':0.,'unresolvedSamples':0}
 if len(idx):
  p.GetPoints().SetData(numpy_to_vtk(v,deep=True));p.Modified();ed=vtk.vtkFeatureEdges();ed.SetInputData(p);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();closed=ed.GetOutput().GetNumberOfCells()==0;row['closed']=bool(closed)
  if not closed:row['unresolvedSamples']=len(idx)
  else:
   di=vtk.vtkImplicitPolyDataDistance();di.SetInput(p)
   def depth(z):
    active=inside(z);d=np.zeros(len(z));d[active]=np.maximum(-np.array([di.EvaluateFunction(i)for i in z[active]]),0);return d
   restD=depth(X0[idx]);c=depth(y[idx])-restD;row['sourceRelativeBad']=int((c>.1).sum());row['maxExtraMm']=float(c.max(initial=0.))
   if q is not None:
    old=depth(q[idx])-restD;row['newComparedHistorical']=int(((old<=.1)&(c>.1)).sum());row['worseComparedHistorical']=int((c>np.maximum(old,.1)+1e-6).sum());row['maxWorseMm']=float((c-old).max(initial=0.))
 rows.append(row)
out={'scope':__doc__,'angle':a,'tag':tag,'candidateSHA':H(P.read_bytes()),'sampleCount':N,'rows':rows,'summary':{k:sum(x[k]for x in rows)for k in ('sourceRelativeBad','newComparedHistorical','worseComparedHistorical','unresolvedSamples')},'releaseReady':False};(O/f'{tag}-{a}-bone-sample.json').write_text(json.dumps(out,indent=2));print(a,tag,out['summary'],[(x['bone'],x['sourceRelativeBad'],x['maxExtraMm'])for x in rows if x['sourceRelativeBad']],flush=True)
