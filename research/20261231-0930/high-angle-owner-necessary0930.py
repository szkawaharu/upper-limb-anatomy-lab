"""Necessary-condition audit for original pinned LAT hypotheses at measured
whole-body high poses. Model geometry only: fixed points cannot be moved by
surface-only optimization. Closed-bone inside sign verified independently of
implicit signed distance; nonclosed surfaces are diagnostic only. Not a
clinical attachment assertion, not a complete surface/contact proof."""
from pathlib import Path
import json,gzip,re,hashlib,numpy as np,vtk
from scipy.spatial.transform import Rotation as R
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));AT=Path('/tmp/atlas0530')
def rd(k):
 q=M['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');X=rd('sourceFloat32')[pins].astype(float)/S;assert dict(zip(*np.unique(owners,return_counts=True)))=={0:619,1:38,2:220}
rigPath=Path('research/20261231-0330/stock-broad-receipt0330.json.gz');sr=json.load(gzip.open(rigPath));assert sr['allPassed'] and not sr['failures'];poses={p['angle']:p['meta']['bones']for p in sr['poses']};assert list(poses)==[0,30,60,90,135,171]
atlas=json.load(open('research/20261230-0330/atlas-receipt0330.json'));assert atlas['allPassed'];indexed={r['id']:r for r in atlas['verified']}
html=Path('index.html').read_text();manifest=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({r['id']:r['file'] for r in manifest});assert len(bones)==82
def tr(z,b):return R.from_quat(b['q']).apply(z-np.array(b['rest'])/S)+np.array(b['p'])/S
def iv(z,b):return R.from_quat(b['q']).inv().apply(z-np.array(b['p'])/S)+np.array(b['rest'])/S
def poly_points(x):
 p=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(np.ascontiguousarray(x),deep=True));p.SetPoints(pt);return p
values=[]
for a,b in poses.items():
 z=X.copy()
 for group,k in [(1,'scapula'),(2,'humerus')]:z[owners==group]=tr(X[owners==group],b[k])
 values.append(z)
def make(fn):
 p=AT/fn;raw=p.read_bytes();q=indexed[fn[:-4]];assert H(raw)==q['sha256'] and hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==q['gitBlobSha1']
 r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();poly=vtk.vtkPolyData();poly.DeepCopy(r.GetOutput());xyz=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(xyz[:,0]+14),1.70/S+xyz[:,2]-1341,xyz[:,1]+72+.08/S];poly.SetPoints(poly_points(v).GetPoints());return poly,v
rows=[];closedCount=0;unc=[];boneManifest=[];summaries={(a,g):{'angle':a,'group':g,'maxSourceDepthMm':0.,'maxPoseDepthMm':0.,'maxAdditionalMm':0.,'sourcePinsInsideOverPoint1':set(),'posePinsInsideOverPoint1':set(),'maxDepthMethodDiffMm':0.}for a in poses for g in ['commonTrunk','scapularUncertainFixedOnly','commonHumerus']}
for k,fn in bones.items():
 poly,v=make(fn);lo,hi=v.min(0),v.max(0);closed=bool(vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(poly));closedCount+=closed
 # Each query is expressed in the exact same original bone-local coordinates.
 allq=np.concatenate([X]+[iv(z,poses[a][k]) if k in poses[a] else z for a,z in zip(poses,values)])
 near=((allq>=lo-1e-8)&(allq<=hi+1e-8)).all(1);ids=np.flatnonzero(near);depth=np.zeros(len(allq));independent=np.zeros(len(allq));implicit=vtk.vtkImplicitPolyDataDistance();implicit.SetInput(poly)
 if len(ids):
  zz=allq[ids];d0=np.asarray([implicit.EvaluateFunction(p) for p in zz]);depth[ids]=np.maximum(-d0,0)
  if closed:
   s=vtk.vtkSelectEnclosedPoints();s.SetInputData(poly_points(zz));s.SetSurfaceData(poly);s.SetTolerance(1e-9);s.CheckSurfaceOn();s.Update();inside=vtk_to_numpy(s.GetOutput().GetPointData().GetArray('SelectedPoints')).astype(bool);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(poly);loc.BuildLocator()
   for i,x in zip(ids[inside],allq[ids[inside]]):
    nearP=[0.,0.,0.];cell=vtk.reference(0);sub=vtk.reference(0);d=vtk.reference(0.);loc.FindClosestPoint(x,nearP,cell,sub,d);independent[i]=float(d)**.5
  else:independent[ids]=depth[ids]
 depth=depth.reshape(7,-1);independent=independent.reshape(7,-1);boneManifest.append({'bone':k,'file':fn,'closed':closed,'sha256':indexed[fn[:-4]]['sha256'],'queryAABBCount':len(ids)})
 for j,a in enumerate(poses,1):
  extra=independent[j]-independent[0];extra0=depth[j]-depth[0]
  for mode,g in [('commonTrunk',0),('scapularUncertainFixedOnly',1),('commonHumerus',2)]:
   sel=owners==g;bad=sel&(extra>.1);bad0=sel&(extra0>.1);w=np.flatnonzero(bad);delta=float(extra[sel].max(initial=0));both=bad&bad0
   t=summaries[a,mode];t['maxSourceDepthMm']=max(t['maxSourceDepthMm'],float(independent[0,sel].max(initial=0)));t['maxPoseDepthMm']=max(t['maxPoseDepthMm'],float(independent[j,sel].max(initial=0)));t['maxAdditionalMm']=max(t['maxAdditionalMm'],delta);t['sourcePinsInsideOverPoint1'].update(pins[sel&(independent[0]>.1)].tolist());t['posePinsInsideOverPoint1'].update(pins[sel&(independent[j]>.1)].tolist());t['maxDepthMethodDiffMm']=max(t['maxDepthMethodDiffMm'],float(np.max(np.abs(independent[j,sel]-depth[j,sel]),initial=0)))
   if not np.array_equal(bad,bad0) and closed:
    unc.append({'angle':a,'bone':k,'group':mode,'independentOnly':pins[bad&~bad0].tolist(),'implicitOnly':pins[bad0&~bad].tolist()})
   if not len(w):continue
   i=int(w[np.argmax(extra[w])]);rows.append({'angle':a,'bone':k,'group':mode,'closed':closed,'count':len(w),'bothSignMethodsCount':int(both.sum()),'maxAdditionalMm':delta,'deepestAdditionalPin':int(pins[i]),'restDepthMm':float(independent[0,i]),'poseDepthMm':float(independent[j,i]),'implicitAdditionalMm':float(extra0[i]),'pinIds':pins[w].tolist()})
 print(k,'closed',closed,'rows so far',len(rows),flush=True)
for t in summaries.values():
 for k in ['sourcePinsInsideOverPoint1','posePinsInsideOverPoint1']:t[k]=len(t[k])
q={'summaries':list(summaries.values()),'scope':__doc__,'stockRigReceiptSHA':H(rigPath.read_bytes()),'sourceSHA':M['files']['sourceFloat32']['sha256'],'pinCounts':{'commonTrunk':619,'scapularUncertainFixedOnly':38,'commonHumerus':220},'angles':list(poses),'bones':boneManifest,'closedBoneCount':closedCount,'rows':rows,'signDisagreement':unc,'releaseReady':False};out=Path('research/20261231-0930/high-angle-owner-necessary0930.json');out.write_text(json.dumps(q,indent=2))
print('complete, closed bones',closedCount,'adverse rows',len(rows),'sign disagreement',len(unc),flush=True)
