"""Read-only dense current solver fixed-owner raw deltoid diagnostic.
Original raw material mapping and inherited endpoint weights unchanged.
Checks each original owner group against other two shoulder bones.
Sampled actual solver plane90/axial0 only; not a clinical claim."""
from pathlib import Path
import sys,hashlib,json,importlib.util,numpy as np
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
D=Path('../grid1500');P=D/'deltoid-raw';R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
s=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(s);s.loader.exec_module(nd)
sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];m=json.load(open(P/'receipt.json'));assert len(m['rows'])==3 and all(x['sourceExact'] for x in m['rows']);RMAP={x['id']:x for x in sr['source']};atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']};rig=json.load(open(D/'rig-dense-eighth1500.json'))['rows'];assert len(rig)==1369
groups=[]
for q in m['rows']:
 k=q['id'];f=RMAP[k]['files']['weights'];raw=(R/'reference'/f['name']).read_bytes();assert H(raw)==f['sha'];X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;parent=np.fromfile(P/f'{k}-parent.bin','<u4');w=np.frombuffer(raw,'<f4')[parent]
 for ww,owner in [(0,q['a']),(1,q['b'])]:
  I=np.flatnonzero(w==ww)
  if len(I):groups.append((k,owner,X[I],I))
print('groups',[(k,o,len(a))for k,o,a,i in groups],flush=True)
def mesh(fn):
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idx[fn[:-4]]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(p));rd.Update();poly=rd.GetOutput();v=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(poly.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(poly)
 q=vtk.vtkPolyData();pp=vtk.vtkPoints();pp.SetData(numpy_to_vtk(v,deep=True));q.SetPoints(pp);q.SetPolys(poly.GetPolys());di=vtk.vtkImplicitPolyDataDistance();di.SetInput(q);return v,f,di
def trans(v,b):return Rotation.from_quat(b['q']).apply(v-np.asarray(b['rest'])/S)+np.asarray(b['p'])/S
def back(v,b):return Rotation.from_quat(b['q']).inv().apply(v-np.asarray(b['p'])/S)+np.asarray(b['rest'])/S
out=[]
for bone,fn in [('clavicle','FMA13322.stl'),('scapula','FMA13395.stl'),('humerus','FMA23130.stl')]:
 V,F,di=mesh(fn);lo=V.min(0);hi=V.max(0)
 with nd.Mesh(V,F) as M:
  def depth(p):
   j=np.flatnonzero(((p>=lo)&(p<=hi)).all(1));d=np.zeros(len(p));u=np.zeros(len(p),bool)
   if len(j):
    ds,_,_,fl,_=M.query(p[j],threads=3);d[j]=np.maximum(-ds,0);u[j]=(fl!=0)&(np.abs(ds)>1e-6)
   return d,u
  for k,owner,X,I in groups:
   if owner==bone:continue
   d0,u0=depth(X);per=[];worst=None
   for start in range(0,len(rig),32):
    sl=rig[start:start+32];Q=np.array([back(trans(X,o['bones'][owner]),o['bones'][bone])for o in sl]);dep,u=depth(Q.reshape(-1,3));dep=dep.reshape(len(sl),len(X));u=u.reshape(dep.shape);extra=dep-d0
    for n,o in enumerate(sl):
     e=extra[n];bad=e>.1;per.append({'angle':o['angle'],'bad':int(bad.sum()),'maxExtraMm':float(e.max(initial=0)),'unresolved':int(u[n].sum()+u0.sum())})
     j=int(e.argmax())
     if worst is None or e[j]>worst['extraMm']:
      worst={'angle':o['angle'],'rawOwnerIndex':int(I[j]),'sourceMm':X[j].tolist(),'posedLocalMm':Q[n,j].tolist(),'sourceDepthMm':float(d0[j]),'posedDepthMm':float(dep[n,j]),'extraMm':float(e[j])}
   first=next((i for i,x in enumerate(per)if x['bad']),None);worst.update(vtkSourceSignedMm=float(di.EvaluateFunction(worst['sourceMm'])),vtkPosedSignedMm=float(di.EvaluateFunction(worst['posedLocalMm'])))
   r={'muscle':k,'owner':owner,'bone':bone,'sourceRawPoints':len(X),'poseSamples':len(per),'badPoses':sum(bool(x['bad'])for x in per),'maxBadPoints':max(x['bad']for x in per),'firstBadAngle':None if first is None else per[first]['angle'],'previousAngle':None if first is None or first==0 else per[first-1]['angle'],'worstWitness':worst,'rows':per,'releaseReady':False};out.append(r);print({k:v for k,v in r.items()if k!='rows'},flush=True)
   (D/'deltoid-owner-motion1530.json').write_text(json.dumps({'scope':__doc__,'rows':out,'complete':len(out)==2*len(groups),'releaseReady':False},separators=(',',':')))
