"""Pointwise feasibility for 291 R7-affected original rhomboid vertices.
Scan one common scalar grid across actual 30/60/90/135 screw trajectories.
For lower angles retain prior chart source-depth allowance; high angle
requires original source-depth + .1mm for R6/R7/scapula. Add 135 static
separating-plane weight intervals. Not joint or continuous contact proof."""
from pathlib import Path
import json,gzip,hashlib,re,numpy as np,vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
from scipy.spatial.transform import Rotation
D=Path('work0330');R=Path('/tmp/stock-trap-high0330/reference');old=Path('work0500/results');O=Path('work0530/results');S=.00555;k='v58RhomboidMajor';X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;orb=json.load(open(old/'chart-orbit-feasibility0500.json'));ids=np.array([q['id']for q in orb['rows']]);t0=np.array([q['currentWeight']for q in orb['rows']]);rig0=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rigs={a:next(r['bones']for r in rig0['stockFrames']if r['angle']==a and r['yaw']==315)for a in (30,60,90,135)};grid=np.linspace(0,1,201);identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
poses={}
for a,bones in rigs.items():
 b=bones['scapula'];rot=Rotation.from_quat(b['q']);r0=np.array(b['rest'])/S;off=np.array(b['p'])/S;om=rot.as_rotvec();d=off-r0;th=np.linalg.norm(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;V=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;vel=np.linalg.solve(V,d);ta=grid[:,None,None];tv=(ta*np.eye(3)+(1-np.cos(th*ta))/th**2*K+(th*ta-np.sin(th*ta))/th**3*K2)@vel;W=Rotation.from_rotvec(grid[:,None]*om).as_matrix();P=np.einsum('mij,nj->nmi',W,X[ids]-r0)+r0+tv[None,:,:];Y=np.fromfile(old/f'{k}-chartbest-{a}.f32','<f4').reshape(-1,3).astype(float)/S;poses[a]=(P,Y[ids],bones)
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));B={'scapula':'FMA13395.stl'};B.update({z['id']:z['file']for z in man});atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);verified={z['id']:z for z in atlas['verified']};good={a:np.ones((len(ids),len(grid)),bool)for a in poses}
rows=[]
for name in ('R7','R6','scapula'):
 fn=B[name];p=Path('/tmp/atlas0530')/fn;assert hashlib.sha256(p.read_bytes()).hexdigest()==verified[fn[:-4]]['sha256'];sr=vtk.vtkSTLReader();sr.SetFileName(str(p));sr.Update();b=sr.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();ed=vtk.vtkFeatureEdges();ed.SetInputData(b);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();assert not ed.GetOutput().GetNumberOfCells();di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b);source=np.array([di.EvaluateFunction(v)for v in X[ids]])
 for a,(P,Y,bones)in poses.items():
  q=bones.get(name,identity);rot=Rotation.from_quat(q['q']);off=np.array(q['p'])/S;rest=np.array(q['rest'])/S;z=rot.inv().apply(P.reshape(-1,3)-off)+rest;cur=rot.inv().apply(Y-off)+rest;dep=np.array([di.EvaluateFunction(v)for v in z]).reshape(len(ids),len(grid));cur=np.array([di.EvaluateFunction(v)for v in cur]);allow=np.maximum(-source,0)+.1
  if a!=135:allow=np.maximum(allow,-cur)
  g=dep+allow[:,None]>=0;good[a]&=g;rows.append({'angle':a,'bone':name,'pointwiseClearWeightCount':int(g.any(1).sum()),'priorAdverse':int((cur+np.maximum(-source,0)+.1<0).sum())});print(rows[-1],flush=True)
plane=json.load(open(O/'contact-plane-interval-v3-0530.json'));pl={v['id']:(v['lo'],v['hi'])for v in plane['rows']};p0=np.array([pl.get(int(i),(0,1))for i in ids]);pm=(grid[None,:]>=p0[:,0,None])&(grid[None,:]<=p0[:,1,None]);high=good[135];allpose=np.logical_and.reduce(list(good.values()));clear=allpose&pm;delta=np.where(clear,np.abs(grid[None,:]-t0[:,None]),np.inf)
def seg(row):
 p=np.r_[False,row,False].astype(int);first=np.flatnonzero(np.diff(p)==1);last=np.flatnonzero(np.diff(p)==-1)-1;return [[float(grid[i]),float(grid[j])]for i,j in zip(first,last)]
per=[{'id':int(i),'baseWeight':float(t),'allAngleAndPlaneSegments':seg(v),'allAngleSegments':seg(aa),'highSegments':seg(bb),'priorGuardPerAngle':{str(a):seg(good[a][ix])for a in good}}for ix,(i,t,v,aa,bb)in enumerate(zip(ids,t0,clear,allpose,high))]
out={'perVertex':per,'scope':__doc__,'vertices':len(ids),'gridSteps':len(grid),'highOnlyClear':int(high.any(1).sum()),'highPlusPlaneClear':int((high&pm).any(1).sum()),'allMeasuredAnglesClear':int(allpose.any(1).sum()),'allAnglesPlusPlanesClear':int(clear.any(1).sum()),'noAllAngleClearIDs':ids[~allpose.any(1)].tolist(),'noAllAngleAndPlaneClearIDs':ids[~clear.any(1)].tolist(),'minChangeMedian':float(np.median(delta.min(1)[clear.any(1)]))if clear.any()else None,'rows':rows,'releaseReady':False}
(O/'orbit-multiangle-v3-0530.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!="perVertex"})
