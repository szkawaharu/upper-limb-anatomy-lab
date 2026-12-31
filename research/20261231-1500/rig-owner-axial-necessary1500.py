"""Necessary-condition axial interval exclusion for unchanged original
anterior-deltoid clavicle-owner raw points. Keep measured shaft direction,
GH position, clavicle/scapula rig fixed per prior research candidate.
No manual input override or new owner. For a closed bone, signed distance
is 1-Lipschitz: midpoint adverse depth minus exact rotation chord bound
can rule out an entire axial interval for that point. Numerical native
signed-depth query with independent VTK midpoint witnesses, conservative
reserve. Not actual trajectory or clinical clearance."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,time
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk,numpy_to_vtkIdTypeArray
from scipy.spatial.transform import Rotation as Rot
D=Path('../grid1500');P=D/'deltoid-raw';R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
meta=json.load(open(D/'owner-rig-compare1500.json'));src=json.load(open(R/'receipt.json'));k='v60DeltAnt';w=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');p=np.fromfile(P/f'{k}-parent.bin','<u4');X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;ids=np.flatnonzero(w[p]==0);X=X[ids];assert len(X)
fixture=json.load(open('tests/fixtures/shoulder-v076-field-calibration.json'));L=fixture['landmarks'];axis=np.asarray(L['EL'])-L['GH'];axis=axis/np.linalg.norm(axis)
# Fixture landmarks are already model-world in the prior q-axis code.
print('axis',axis.tolist(),'rawClaviclePins',len(ids),flush=True)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));a=next(x for x in atlas['verified']if x['id']=='FMA23130');fn=Path('/tmp/atlas0530/FMA23130.stl');assert H(fn.read_bytes())==a['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(fn));rd.Update();b=rd.GetOutput();V=vtk_to_numpy(b.GetPoints().GetData()).astype(float);V=np.c_[-(V[:,0]+14),1.70/S+V[:,2]-1341,V[:,1]+72+.08/S];F=vtk_to_numpy(b.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(b)
poly=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V,deep=True));poly.SetPoints(pt);cells=vtk.vtkCellArray();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(np.c_[np.full(len(F),3),F].astype(np.int64).ravel(),deep=True));poly.SetPolys(cells);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly)
def tx(x,b):return Rot.from_quat(b['q']).apply(x-np.array(b['rest'])/S)+np.array(b['p'])/S
def inv(x,b):return Rot.from_quat(b['q']).inv().apply(x-np.array(b['p'])/S)+np.array(b['rest'])/S
rows=[];modes=['stock','sourceNormalSpline','sourcePatchPivot','fixedMarker-fixed-scapula','fixedMarker-1.0']
with nd.Mesh(V,F)as mesh:
 d0,f,bc,flag,wind=mesh.query(X,threads=2);assert not(((flag!=0)&(np.abs(d0)>1e-6)).any());reserve=np.maximum(-d0,0)
 for r in meta['rows']:
  angle,mode=r['angle'],r['mode']
  if angle not in [60,90,135,171]or mode not in modes:continue
  rig=r['bones'];b=rig['humerus'];gh=np.array(b['rest'])/S;y=inv(tx(X,rig['clavicle']),b)-gh;rad=np.linalg.norm(y-y@axis[:,None]*axis,axis=1);unc=0;summary=[];witness=[]
  def sample(theta,width):
   nonlocal_unused=0
   p0=Rot.from_rotvec(-np.deg2rad(theta)*axis).apply(y)+gh;d,f,bc,flag,wind=mesh.query(p0,threads=2);extra=np.maximum(-d,0)-reserve
   chord=2*rad*np.sin(np.deg2rad(width/4));valid=(flag==0)&(d<0)
   slack=np.where(valid,extra-.1-chord-1e-5,-np.inf);i=int(np.argmax(slack));best=float(slack[i]);mx=int(np.argmax(extra));ok=best>0
   rec={'centerDeg':theta,'intervalDeg':width,'certifiedBlocked':bool(ok),'sampleAdverseCount':int((extra>.1).sum()),'sampleMaxExtraMm':float(extra.max()),'sampleWitnessRawId':int(ids[mx]),'invalidQueries':int(((flag!=0)&(np.abs(d)>1e-6)).sum()),'boundSlackMm':best if np.isfinite(best)else None}
   if ok:
    witness.append({'centerDeg':theta,'intervalDeg':width,'rawId':int(ids[i]),'sourceDepthMm':float(d0[i]),'midpointDepthMm':float(d[i]),'rotationRadiusMm':float(rad[i]),'maxChordMm':float(chord[i]),'slackMm':best,'vtkMidpointDepthMm':float(di.EvaluateFunction(p0[i]))})
   return rec
  # 72 intervals partition entire 360 degrees. Re-evaluate only unresolved
  # cells at 1 degree, retaining the original exact unchanged constraints.
  for i in range(72):
   q=sample(i*5+2.5,5.)
   if q['certifiedBlocked']:summary.append(q)
   else:
    for j in range(5):summary.append(sample(i*5+j+.5,1.))
  assert abs(sum(q['intervalDeg']for q in summary)-360)<1e-10
  assert all(abs(x['midpointDepthMm']-x['vtkMidpointDepthMm'])<1e-6 for x in witness)
  covered=sum(q['intervalDeg']for q in summary if q['certifiedBlocked']);r0={'angle':angle,'mode':mode,'sourceRawPinCount':len(ids),'shaftAxis':axis.tolist(),'coveredBlockedDeg':covered,'whole360Blocked':covered==360,'minimumBoundSlackMm':min([w['slackMm']for w in witness]or[0]),'minSampleAdverseCount':min(q['sampleAdverseCount']for q in summary),'minSampleMaxExtraMm':min(q['sampleMaxExtraMm']for q in summary),'unresolvedIntervals':[q for q in summary if not q['certifiedBlocked']],'intervals':summary,'witnesses':witness,'releaseReady':False};rows.append(r0);print(angle,mode,covered,r0['minSampleAdverseCount'],round(r0['minSampleMaxExtraMm'],3),'sec',round(time.time()-ts),flush=True)
  (D/'rig-owner-axial-necessary1500.json').write_text(json.dumps({'scope':__doc__,'ownerRigSourceSHA':H((D/'owner-rig-compare1500.json').read_bytes()),'rawSourceSHA':H(X.tobytes()),'rawIdsSHA':H(ids.astype('<u4').tobytes()),'boneSHA':H(fn.read_bytes()),'rows':rows,'complete':len(rows)==20,'seconds':time.time()-ts,'releaseReady':False},separators=(',',':')))
