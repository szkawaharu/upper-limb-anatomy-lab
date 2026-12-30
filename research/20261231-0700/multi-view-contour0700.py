"""Same actual camera/body CPU raster provenance of foreground expansion.
Identify source triangles in newly exposed body outline, not an anatomical
or actual GPU semantic claim. Only add research guard source IDs."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys
from scipy.ndimage import label
from scipy.spatial.transform import Rotation
D=Path('work0330');O=Path('work0700/results');R=Path('/tmp/stock-trap-high0330');A=D/'payload';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
src=(D/'repo/research/20261231-0330/shoulder-source0330.py').read_text();exec(src[src.index('def basis('):src.index("boneIds={'scapula'")])
rr=json.load(gzip.open(D/'repo/research/20261231-0600/actual-delt0600-receipt.json.gz'));m=json.load(open('work0500/render-payload/moving-manifest0500.json'));sr=json.load(open(R/'receipt.json'));tag=sys.argv[1];roi=(290,100,520,300)
parts=[]
for p in sr['source']:
 k=p['id'];f=np.fromfile(R/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);v=np.fromfile(R/f'{k}-135.f32','<f4').reshape(-1,3)
 q=next((q for q in m['rows']if q['kind']==k and q['angle']==135 and 'moving'in q['modes']),None)
 if q:
  v=np.fromfile(Path('work0500/render-payload')/q['file'],'<f4').reshape(-1,3);assert H(v.tobytes())==q['positionSHA']
  if k=='v59TrapUpper':f=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3)
 parts.append((k,v,f))
mid=next(i for i,(k,v,f)in enumerate(parts)if k=='v60DeltMid');_,V0,F=parts[mid];V=np.fromfile(O/f'v60DeltMid-{tag}-135.f32','<f4').reshape(-1,3);changed=np.any(V0!=V,axis=1)
rows=[];lock=set();allids=set()
for fi in [0,3,6]:
 fr=rr['frames'][fi];c=fr['camera'];yaw=fr['yaw'];oldLayers=[raster(v,f,roi,c)for k,v,f in parts];dep=np.stack([z[1]for z in oldLayers]);old=np.isfinite(dep.max(0));cur=raster(V,F,roi,c);dep[mid]=cur[1];new=np.isfinite(dep.max(0));own=dep.argmax(0);add=(new&~old)&(own==mid);rem=old&~new;lab,num=label(add);clusters=[]
 for i in range(1,num+1):
  pix=np.argwhere(lab==i);ys,xs=pix[:,0],pix[:,1];fs=np.unique(cur[0][lab==i]);fs=fs[fs>=0];vs=np.unique(F[fs]);vs=vs[changed[vs]]
  clusters.append({'pixels':len(pix),'bbox':[int(xs.min()+roi[0]),int(ys.min()+roi[1]),int(xs.max()+roi[0]),int(ys.max()+roi[1])],'faceIDs':fs.tolist(),'movedVertexIDs':vs.tolist()});allids.update(map(int,vs))
  # Guard substantial connected protrusions, not harmless subpixel shading;
  # actual WebKit check remains distinct. Threshold is optimization target,
  # not release acceptance.
  if len(pix)>=3:lock.update(map(int,vs))
 rows.append({'yaw':yaw,'added':int(add.sum()),'removed':int(rem.sum()),'clusters':sorted(clusters,key=lambda x:-x['pixels'])})
 print(tag,yaw,'added',int(add.sum()),'removed',int(rem.sum()),'clusters',[(x['pixels'],x['bbox'])for x in sorted(clusters,key=lambda x:-x['pixels'])[:5]],'locks',len(lock),flush=True)
(O/f'{tag}-multiview0700.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'lockedVertexIDs':sorted(lock),'allAddedVertexIDs':sorted(allids),'rows':rows,'releaseReady':False},indent=2))
