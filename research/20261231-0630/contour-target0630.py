"""CPU orthographic shoulder contour target from same prior actual camera
and exact stock/previous visually improved but rejected F32 meshes.
Only a target for optimization; actual WebKit pixels remain separate."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from scipy.spatial.transform import Rotation
from PIL import Image
D=Path('work0330');O=Path('work0630/results');R=Path('/tmp/stock-trap-high0330');A=D/'payload';S=.00555
H=lambda b:hashlib.sha256(b).hexdigest()
src=(D/'repo/research/20261231-0330/shoulder-source0330.py').read_text();exec(src[src.index('def basis('):src.index("boneIds={'scapula'")])
r=json.load(gzip.open(D/'repo/research/20261231-0600/actual-delt0600-receipt.json.gz'));fr=r['frames'][0];assert fr['angle']==135 or fr['fullPose']['elev']==135;c=fr['camera'];m=json.load(open('work0500/render-payload/moving-manifest0500.json'));sr=json.load(open(R/'receipt.json'))
roi=(290,100,520,300);parts=[];layers=[]
for p in sr['source']:
 k=p['id'];f=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);v=np.fromfile(R/f'{k}-135.f32','<f4').reshape(-1,3)
 q=next((q for q in m['rows'] if q['kind']==k and q['angle']==135 and 'moving'in q['modes']),None)
 if q:
  v=np.fromfile(Path('work0500/render-payload')/q['file'],'<f4').reshape(-1,3);assert H(v.tobytes())==q['positionSHA']
  if k=='v59TrapUpper':f=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3)
 parts.append((k,v,f));layers.append(raster(v,f,roi,c))
idx=next(i for i,(k,v,f) in enumerate(parts)if k=='v60DeltMid');k,v,f=parts[idx];new=np.fromfile('work0600/render-payload/v60DeltMid-135-stockfit0600.f32','<f4').reshape(-1,3);assert H(v.tobytes())==next(q['sha']for q in json.load(open('work0600/results/deltoid-stock-and-raw0600.json'))['stock']if q['angle']==135)
dep=np.stack([x[1]for x in layers]);own=dep.argmax(0);old=np.isfinite(dep.max(0));dep[idx]=raster(new,f,roi,c)[1];nmask=np.isfinite(dep.max(0))
# Right-edge-most visible muscle pixels, excluding rows outside ROI and left-side.
right=np.where(old,np.arange(old.shape[1])[None,:],-1).max(1);newright=np.where(nmask,np.arange(old.shape[1])[None,:],-1).max(1);pixels=[];ids=[];faceWeights={}
for y,x in enumerate(right):
 if x<3 or x>=old.shape[1]-1 or right[y]-newright[y]<1:continue
 for j in range(max(0,x-2),x+1):
  if old[y,j]and own[y,j]==idx:
   ti=int(layers[idx][0][y,j]);b=layers[idx][2][y,j]
   if ti<0:continue
   pixels.append([int(y+roi[1]),int(j+roi[0]),int(right[y]-newright[y]),ti,b.tolist()])
   for i,w in zip(f[ti],b):faceWeights[int(i)]=faceWeights.get(int(i),0)+float(w)*(right[y]-newright[y])
z={'scope':__doc__,'camera':c,'roi':roi,'rightShrinkRows':int((right-newright>0).sum()),'maxShrinkPx':int((right-newright).max()),'actualPreviousVisibleCandidate':'stockfit0600','targetPixels':pixels,'targetVertexWeights':faceWeights,'rightVector':basis(c)[0].tolist(),'stockSHA':H(v.tobytes()),'targetSHA':H(new.tobytes()),'releaseReady':False}
print('TARGET',len(pixels),len(faceWeights),z['maxShrinkPx'],z['rightShrinkRows']);(O/'contour-target0630.json').write_text(json.dumps(z,indent=2))
