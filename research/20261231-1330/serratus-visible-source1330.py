"""Trace actual new bone-pixel appearance differences introduced only by
the separate serratus chart, matched camera/LAT/rig and stock serratus.
Source nearest correspondence and screen-space guide are numerical,
not proof of intended anatomical coverage. Do not hide bones or move pins."""
from pathlib import Path
import json,hashlib,numpy as np,sys
from scipy.ndimage import binary_erosion
from scipy.spatial import cKDTree
from PIL import Image
# Reuse previous independent camera and VTK locator definitions only.
s=Path('research/20261231-1030/visible-patch-correspondence1030.py').read_text()
s=s[s.index('from pathlib'):s.index('# Load exact chart fields')]
# reuse geometry/definitions with serratus exact source rather than LAT.
s=s.replace("s=next(x for x in stock['source']if x['id']=='v59Lat')","s=next(x for x in stock['source']if x['id']=='v58Serratus')").replace("p['files']['v59Lat']","p['files']['v58Serratus']")
a=s.index("M=json.load(open(P/'manifest.json'))");b=s.index('def loc',a)
s=s[:a]+"""P=Path('../grid1300/serratus');q=json.load(open(P/'canonical-source-receipt.json'));X=np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3);F0=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);assert H(X.tobytes())==q['canonicalSourceWorldSHA']
"""+s[b:]
exec(compile(s,'serratus-source-visible-trace','exec'))
import importlib.util
sp=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g)
O=Path('../grid1300');Z=np.load(O/'serratus-canonical-chart-h12.npz');P0=O/'serratus-canonical-chart-h12-part';A0=np.fromfile(P0/'serratus-source-mm.bin','<f8').reshape(-1,3);Y0=np.fromfile(P0/'serratus-decoded.bin','<f8').reshape(-1,3)/S;Fsplit=np.fromfile(P0/'serratus-faces.bin','<u4').reshape(-1,3);ground=json.load(open(P0/'receipt.json'));assert H(A0.tobytes())==ground['sourceMmSHA']
jj,ww=g.weights(A0,Z['lo'],Z['n'],float(Z['step']));frozen=np.zeros(len(Z['field']),bool);frozen[Z['staticNodes']]=True;freedom=np.sum((ww*~frozen[jj])**2,axis=1)
# nearest source correspondence rather than arbitrary free distant muscle
# vertices; only same local patch within 10mm source distance, and enough
# free weight response. Distances remain guide metrics.
tree=cKDTree(A0);rows=[];samples=[];guides=[]
for mode in ['fixed','slide']:
 C=O/'ci-samebody'/mode;rc=json.load(open(C/'receipt.json'));assert json.load(open(C/'samebody-proof1300.json'))['rawFramesVerified']==9
 for view in ['lateral','oblique','default315']:
  cam=next(q['r']['camera']for q in rc['frames']if q['view']==view and not q['both']);bone=im(f'bone-{view}.png');stockIm=np.asarray(Image.open(C/f'{view}-lat-only.png').convert('RGBA'));both=np.asarray(Image.open(C/f'{view}-both.png').convert('RGBA'));rgb=bone[:,:,:3].astype(int)
  pale=(rgb[:,:,0]>=rgb[:,:,1])&(rgb[:,:,1]>=rgb[:,:,2])&(rgb[:,:,0]>65)&(rgb[:,:,1]>45)&(rgb[:,:,0]-rgb[:,:,1]<45);mask=binary_erosion(pale,structure=np.ones((3,3),bool))
  if view=='oblique':
   roi=np.zeros_like(mask);roi[270:620,195:480]=True;mask&=roi
  elif view=='lateral':
   roi=np.zeros_like(mask);roi[260:620,190:500]=True;mask&=roi
  old=mask&np.all(bone==stockIm,axis=2);new=mask&np.all(bone==both,axis=2)&~old
  # Thin slits are part of the user's visible problem. Do not erode
  # away the whole changed mask; use every second pixel plus edge sample.
  pix=np.argwhere(new);hits=[];miss=0;guide=[];used=set();target,vx,vy,axis,r,t=transform(cam);T=np.stack([vx,vy,.35*axis])
  for y,x in pix:
   if (int(x)+2*int(y))%3:continue
   a,b=ray(cam,[x,y]);tt=vtk.reference(0.);xyz=[0.,0.,0.];pc=[0.,0.,0.];sub=vtk.reference(0);cell=vtk.reference(0)
   if not stockLoc.IntersectWithLine(a,b,1e-9,tt,xyz,pc,sub,cell):miss+=1;continue
   k=int(cell);w=bary(B[F[k]],np.asarray(xyz));assert w.min()>-1e-6 and w.max()<1+1e-6
   rest=w@A[F[k]];native,f0,d=closest(srcLoc,rest);assert np.linalg.norm(project(cam,np.asarray(xyz))-[x,y])<1e-5
   j0,w0=g.weights(native.reshape(1,3)/S,Z['lo'],Z['n'],float(Z['step']));pose=np.einsum('ij,ijk->ik',w0,Z['field'][j0])[0]*S;delta=project(cam,pose)-[x,y];fr=float(np.sum((w0*~frozen[j0])**2));rec={'xy':[int(x),int(y)],'stockTriangle':k,'nativeTriangle':f0,'sourceDistanceMm':float(d/S),'screenMismatchPx':float(np.linalg.norm(delta)),'poseDiscrepancyMm':float(np.linalg.norm(pose-np.asarray(xyz))/S),'sameSourceFreeSensitivitySquared':fr,'nativePointMm':(native/S).tolist(),'stockPosePointMm':(np.asarray(xyz)/S).tolist()};hits.append(rec)
   if d/S>.5:continue
   ids=np.array(tree.query_ball_point(native/S,10.0));ids=ids[freedom[ids]>.06]
   if not len(ids):continue
   dest=np.asarray(xyz)/S;dist=np.linalg.norm((Y0[ids]-dest)@T.T,axis=1);sc=dist**2/(.15+freedom[ids])+np.array([1.5 if int(i) in used else 0. for i in ids]);v=int(ids[sc.argmin()]);used.add(v);diff=Y0[v]-dest
   guide.append({'xy':[int(x),int(y)],'sourceVertex':v,'sourcePointMm':A0[v].tolist(),'sourceDistanceToRayMm':float(np.linalg.norm(A0[v]-native/S)),'targetPointMm':dest.tolist(),'freeSensitivitySquared':float(freedom[v]),'projectedErrorMm':float(np.linalg.norm(diff@T[:2].T)),'depthDifferenceMm':float(diff@axis),'axis':axis.tolist()})
  row={'mode':mode,'view':view,'newExposedPixels':int(new.sum()),'samplePixels':len(hits)+miss,'stockSerratusRayHits':len(hits),'misses':miss,'sourceMatch05Mm':sum(h['sourceDistanceMm']<=.5 for h in hits),'guideSamples':len(guide),'distinctGuideVertices':len(used),'medianSourceDistanceMm':float(np.median([h['sourceDistanceMm']for h in hits]))if hits else None,'medianSameSourceFreeSensitivitySquared':float(np.median([h['sameSourceFreeSensitivitySquared']for h in hits]))if hits else None,'medianScreenMismatchPx':float(np.median([h['screenMismatchPx']for h in hits]))if hits else None,'medianGuideProjectedErrorMm':float(np.median([h['projectedErrorMm']for h in guide]))if guide else None};rows.append(row);samples.extend([{**h,'mode':mode,'view':view}for h in hits]);guides.extend([{**h,'mode':mode,'view':view}for h in guide]);print(row,flush=True)
Path('../grid1330/serratus-visible-source1330.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'samples':samples,'guides':guides,'releaseReady':False},indent=2))
