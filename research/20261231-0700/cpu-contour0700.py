"""CPU orthographic shoulder contour target from same prior actual camera
and exact stock/previous visually improved but rejected F32 meshes.
Only a target for optimization; actual WebKit pixels remain separate."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from scipy.spatial.transform import Rotation
from PIL import Image
D=Path('work0330');O=Path('work0700/results');R=Path('/tmp/stock-trap-high0330');A=D/'payload';S=.00555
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

idx=next(i for i,(k,v,f)in enumerate(parts)if k=='v60DeltMid')
dep=np.stack([q[1]for q in layers]);old=np.isfinite(dep.max(0));right=np.where(old,np.arange(old.shape[1])[None,:],-1).max(1);rows=[]
variants={p.stem.replace('v60DeltMid-135-',''):p for p in Path('/tmp/deltoid-smooth0700').glob('v60DeltMid-135-*.f32')if not p.name.endswith('diag.f32')}
variants.update({p.stem.removeprefix('v60DeltMid-').removesuffix('-135'):p for p in O.glob('v60DeltMid-arap-*-135.f32')})
for tag,path in sorted(variants.items()):
 ds=dep.copy();ks=['v60DeltMid']
 for k in ks:
  i=next(j for j,(n,v,f)in enumerate(parts)if n==k);f=parts[i][2];v=np.fromfile(path,'<f4').reshape(-1,3);ds[i]=raster(v,f,roi,c)[1]
 now=np.isfinite(ds.max(0));rr=np.where(now,np.arange(now.shape[1])[None,:],-1).max(1);d=right-rr;row={'tag':tag,'foregroundRemoved':int((old&~now).sum()),'foregroundAdded':int((now&~old).sum()),'rightMaxShrink':int(d.max()),'rightMaxGrow':int(-d.min()),'rowsShrink':int((d>0).sum()),'rowsGrow':int((d<0).sum()),'rowsShrinkOver2':int((d>2).sum()),'rowsGrowOver2':int((d<-2).sum())};rows.append(row);print(row,flush=True)
(O/'cpu-contour-compare0700.json').write_text(json.dumps({'scope':'CPU contour raster relative to same actual camera and 17 muscle meshes; not real GPU or clinical silhouette.', 'rows':rows,'releaseReady':False},indent=2))
