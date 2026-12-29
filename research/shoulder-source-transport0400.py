"""Research-only source-local visual provenance. For each observed newly
visible bone ray at 90°, undo only that bone's calibrated rigid motion.
Determine whether the native neutral trapezius actually covered that bone
ray, with source mesh IDs and nearest source crossing. No stock shape
is assumed anatomically correct, and no new pins are introduced."""
from pathlib import Path
import json,numpy as np,hashlib,sys, vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
R=Path('research');O=Path('/tmp/shoulder0400');O.mkdir(exist_ok=True)
# Reuse verified exact source reader, without re-running pair diagnostics.
s=(R/'four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'four90 source helper','exec'))
# O defined by prior helper; reset output.
O=Path('/tmp/shoulder0400');O.mkdir(exist_ok=True)
qpath=R/'20261230-0330/shoulder-provenance0330.npz';q=np.load(qpath);assert len(q['pixel'])==906 and (q['names'][q['priorID']]=='v59TrapUpper').all()
X,Y,F,C=reg['trap'];classes=np.frombuffer(src['trap-classes.u8'],'u1');assert np.array_equal(C,classes>0)
pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(X),deep=True));cells=vtk.vtkCellArray()
conn=np.ascontiguousarray(np.c_[np.full(len(F),3),F].astype(np.int64)).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(conn,deep=True));po=vtk.vtkPolyData();po.SetPoints(pts);po.SetPolys(cells)
loc=vtk.vtkStaticCellLocator();loc.SetDataSet(po);loc.BuildLocator()
tree=vtk.vtkOBBTree();tree.SetDataSet(po);tree.BuildLocator()
cam={'yaw':5.497787143782138,'pitch':.075};yaw=cam['yaw'];pitch=cam['pitch'];direction=np.array([np.sin(yaw)*np.cos(pitch),np.sin(pitch),np.cos(yaw)*np.cos(pitch)])
xdir=np.cross([0,1,0],direction);xdir/=N(xdir);ydir=np.cross(direction,xdir)
def bary(x,t):
 sol=np.linalg.lstsq((t[1:]-t[0]).T,x-t[0],rcond=None)[0];return np.r_[1-sol.sum(),sol]
def query_ray(x,d):
 p=vtk.vtkPoints();ids=vtk.vtkIdList();tree.IntersectWithLine(x.tolist(),(x+60*d).tolist(),p,ids)
 if p.GetNumberOfPoints()==0:return []
 ans=[]
 for j in range(p.GetNumberOfPoints()):
  u=np.array(p.GetPoint(j));fid=ids.GetId(j);t=F[fid];w=bary(u,X[t]);dist=(u-x)@d
  if dist < -1e-5 or np.min(w)<-1e-3:continue
  ans.append((dist,u,fid,np.clip(w,0,1)/np.clip(w,0,1).sum()))
 return sorted(ans,key=lambda a:a[0])
out=[];targets=[]
for pix,bone,bface,bpoint in zip(q['pixel'],q['newID'],q['newFace'],q['newPoint']):
 bname=str(q['names'][bone]);rig=cfg['rig'][bname];rot=Rotation.from_quat(rig['q']);x=rot.inv().apply(bpoint-np.array(rig['p']))/S+np.array(rig['rest'])/S;d=rot.inv().apply(direction)
 p0=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);ds=vtk.reference(0.);loc.FindClosestPoint(x,p0,ci,si,ds)
 ray=query_ray(x,d);r={'pixel':pix.tolist(),'bone':bname,'boneFace':int(bface),'neutralClosestMm':float(np.sqrt(float(ds))),'neutralRayCrossings':len(ray),'sourceBonePointMm':x.tolist()}
 if ray:
  t,u,j,w=ray[0];tri=F[j];target=rot.apply((u-np.array(rig['rest'])/S))+np.array(rig['p'])/S;current=w@Y[tri];diff=target-current
  r.update({'neutralFirstCrossMm':float(t),'neutralLastCrossMm':float(ray[-1][0]),'sourceFace':int(j),'sourceVertices':tri.tolist(),'barycentric':w.tolist(),'sourcePointMm':u.tolist(),'candidateOwnerClasses':classes[tri].tolist(),'transportDisplacementMm':float(N(diff)),'cameraOffsetMm':float(diff@direction),'screenOffsetMm':float(np.hypot(diff@xdir,diff@ydir)),'sourceTransportTargetMm':target.tolist(),'candidatePointMm':current.tolist(),'candidateDepthRelativeBoneMm':float((current-bpoint/S)@direction)})
  targets.append((len(out),tri,w,target,diff))
 out.append(r)
summary={}
for k in ['clavicle','humerus','scapula']:
 a=[r for r in out if r['bone']==k];z=[r for r in a if r['neutralRayCrossings']]
 entry={'count':len(a),'neutralRayCovered':len(z),'closestMedianMm':float(np.median([r['neutralClosestMm'] for r in a]))}
 for l in [1,3,5,10,20,40,60]:
  v=[r for r in z if r['neutralFirstCrossMm']<=l];entry[f'coveredWithin{l}mm']=len(v)
 if z:entry.update({'firstCrossMedianMm':float(np.median([r['neutralFirstCrossMm'] for r in z])),'transportMedianMm':float(np.median([r['transportDisplacementMm'] for r in z])),'transportMaxMm':max(r['transportDisplacementMm'] for r in z),'transportCameraMedianMm':float(np.median([r['cameraOffsetMm'] for r in z])),'fullyFree':sum(all(c==0 for c in r['candidateOwnerClasses']) for r in z),'exactOwnerAllThree':sum(all(c>0 for c in r['candidateOwnerClasses']) for r in z)})
 summary[k]=entry
np.savez_compressed(O/'source-ray-targets0400.npz',row=np.array([a[0]for a in targets]),tri=np.array([a[1]for a in targets]),bary=np.array([a[2]for a in targets]),target=np.array([a[3]for a in targets]),diff=np.array([a[4]for a in targets]))
result={'scope':'Research source-local ray correspondence using identical original native source and exact bone transforms; visual coverage diagnostic only; no anatomical ground truth, no extra pins.','inputWitnessSHA':H(qpath.read_bytes()),'witnessCount':len(out),'targetSHA':H((O/'source-ray-targets0400.npz').read_bytes()),'summary':summary,'rows':out,'releaseReady':False}
(O/'source-ray0400.json').write_text(json.dumps(result,indent=2));print(json.dumps(summary,indent=2),flush=True)
