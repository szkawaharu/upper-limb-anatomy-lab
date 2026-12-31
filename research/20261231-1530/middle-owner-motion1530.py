"""Source-bound middle-trapezius raw inherited scapula-owner points,
all 1369 original solver poses. Direct source-relative clavicle and
humerus depth diagnostic. No free-surface optimizer can repair an
adverse actual fixed-owner point without changing the rig or owner
constraint. Model geometry only, not clinical or anatomical validation.
"""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util
import vtk
from vtk.util.numpy_support import vtk_to_numpy
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid1500');P=D/'neighbor-raw1430';R=Path('/tmp/stock-component1000');S=.00555
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
H=lambda b:hashlib.sha256(b).hexdigest();receipt=json.load(open(R/'receipt.json'));assert receipt['allPassed'];k='v59TrapMiddle';src=next(x for x in receipt['source'] if x['id']==k);fr=src['files']['weights'];raw=(R/'reference'/fr['name']).read_bytes();assert H(raw)==fr['sha']
X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;par=np.fromfile(P/f'{k}-parent.bin','<u4');C=np.frombuffer(raw,'<f4')[par]==1;I=np.flatnonzero(C);X=X[C];assert len(X)==276
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']}
rows=json.load(open(G/'rig-dense-eighth1500.json'))['rows'];assert len(rows)==1369
# Rigid transport exact actual owner condition; precheck actual measured five.
a=json.load(open(G/'intermediate-actual/receipt.json'))
for x in a['frames']:
 if x['angle'] not in [45,75,105,130,132]:continue
 q=next(r['bones']for r in rows if r['angle']==x['angle'])
 assert all(np.max(np.abs(np.array(x['bones'][b][key])-np.array(v)))<=1e-12 for b,o in q.items()for key,v in o.items())
def mesh(fn):
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idx[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();poly=rd.GetOutput();v=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(poly.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(poly)
 q=vtk.vtkPolyData();pp=vtk.vtkPoints();pp.SetData(__import__('vtk.util.numpy_support',fromlist=['numpy_to_vtk']).numpy_to_vtk(v,deep=True));q.SetPoints(pp);q.SetPolys(poly.GetPolys());vd=vtk.vtkImplicitPolyDataDistance();vd.SetInput(q)
 return v,f,vd
def trans(v,b):return Rotation.from_quat(b['q']).apply(v-np.asarray(b['rest'])/S)+np.asarray(b['p'])/S
def back(v,b):return Rotation.from_quat(b['q']).inv().apply(v-np.asarray(b['p'])/S)+np.asarray(b['rest'])/S
Y=np.array([trans(X,r['bones']['scapula'])for r in rows]);out=[]
for bone,file in [('clavicle','FMA13322.stl'),('humerus','FMA23130.stl')]:
 V,F,vd=mesh(file);lo=V.min(0);hi=V.max(0);P0=np.array([back(y,r['bones'][bone])for y,r in zip(Y,rows)])
 with nd.Mesh(V,F) as M:
  def depth(p):
   sel=np.flatnonzero(((p>=lo)&(p<=hi)).all(1));d=np.zeros(len(p));u=np.zeros(len(p),bool)
   if len(sel):
    ds,fi,bc,flag,w=M.query(p[sel],threads=3);d[sel]=np.maximum(-ds,0);u[sel]=(flag!=0)&(np.abs(ds)>1e-6)
   return d,u
  d0,u0=depth(X);dep,u=depth(P0.reshape(-1,3));dep=dep.reshape(len(rows),len(X));u=u.reshape(dep.shape)
 extra=dep-d0;bad=extra>.1;ij=np.unravel_index(extra.argmax(),extra.shape);i,j=map(int,ij)
 # For strongest actual sample, independent VTK distance in rest/posed local.
 witness={'angle':rows[i]['angle'],'sourceRawIndex':int(I[j]),'sourceMm':X[j].tolist(),'posedLocalMm':P0[i,j].tolist(),'sourceDepthMm':float(d0[j]),'posedDepthMm':float(dep[i,j]),'extraMm':float(extra[i,j]),'vtkSourceSignedMm':float(vd.EvaluateFunction(X[j])),'vtkPosedSignedMm':float(vd.EvaluateFunction(P0[i,j]))}
 per=[{'angle':r['angle'],'bad':int(b.sum()),'maxExtraMm':float(e.max(initial=0)),'unresolved':int(uu.sum()+u0.sum())}for r,b,e,uu in zip(rows,bad,extra,u)]
 first=next((i for i,x in enumerate(per)if x['bad']),None)
 result={'bone':bone,'rawOwnerPoints':len(X),'sampledPoses':len(rows),'badPoses':int(bad.any(1).sum()),'firstBadAngle':None if first is None else rows[first]['angle'],'previousAngle':None if first is None or first==0 else rows[first-1]['angle'],'maxBadPoints':int(bad.sum(1).max()),'worstWitness':witness,'rows':per,'releaseReady':False}
 out.append(result);print({k:v for k,v in result.items()if k!='rows'},flush=True)
(G/'middle-owner-motion1530.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
