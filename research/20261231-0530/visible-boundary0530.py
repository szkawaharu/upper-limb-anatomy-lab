"""Actual WebKit raw red/beige color adjacency at 135 degrees, compared to
CPU frontmost candidate muscle face. Source face/edge ratios and exact
IDs at supported visible muscle boundary. CPU label is not a GPU semantic
pass; do not infer clinical coverage or change attachments based on color."""
from pathlib import Path
import numpy as np,json,collections
from scipy.ndimage import binary_dilation
srcText=Path('work0330/shoulder-source0330.py').read_text()
prefix=srcText[:srcText.index('roi=(320,155,450,235)')].replace("R=Path('/tmp/stock-trap0330')","R=Path('/tmp/stock-trap-high0330')").replace("OUT=D/'results';IMG=Path('work0300/actual-coupled')","OUT=Path('work0530/results');IMG=Path('work0500/actual-moving')")
exec(compile(prefix,'source-projection','exec'))
roi=(290,100,520,300);a=135;rows=[];witness=[];pose=next(x for x in sr['poses']if x['angle']==a)
# exact matching candidate uploads for six changed meshes
shas={x['kind']:x['positionSHA']for x in rr['uploads']if x['angle']==135 and 'moving'in x['modes']}
changed=set(shas);parts=[]
for p in sr['source']:
 k=p['id'];f=rd(R/'reference',p['files']['faces'],'<u4');x=rd(R/'reference',p['files']['rest'],'<f4').astype(float)/S;v=rd(R,pose['files'][k],'<f4')
 if k=='v59TrapUpper':
  f=F;x=X;v=np.fromfile(D/'results/ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3);assert H(v.tobytes())==shas[k]
 elif k in changed:
  v=np.fromfile(Path('work0500/results')/f'{k}-chartbest-135.f32','<f4').reshape(-1,3);assert H(v.tobytes())==shas[k]
 y=v.astype(float)/S;T=x[f];U=y[f];length=lambda t:np.linalg.norm(np.roll(t,-1,axis=1)-t,axis=2);er=length(U)/length(T);area=lambda t:np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1);ar=area(U)/area(T)
 parts.append((k,v,f,er,ar))
for j in (8,11,14):
 fr=rr['frames'][j];c=fr['camera'];im=np.array(Image.open(IMG/f'trap-compare-{j}.png').convert('RGBA'));assert H(im[::-1].tobytes())==fr['capture']['sha'];z=im[roi[1]:roi[3],roi[0]:roi[2]];bg=beige(z);R0,G0,B0=np.moveaxis(z[:,:,:3].astype(float),-1,0);red=(R0>60)&(R0>G0*1.35)&(R0>B0*1.25)&~bg
 ma=red&binary_dilation(bg,iterations=2);indices=[];depth=[]
 for k,v,f,er,ar in parts:
  I,D0,_=raster(v,f,roi,c);indices.append(I);depth.append(D0)
 depth=np.stack(depth);ID=depth.argmax(0);valid=np.isfinite(depth.max(0));row={'angle':a,'yaw':fr['yaw'],'ROI':roi,'actualRedPixels':int(red.sum()),'actualRedNearBeige':int(ma.sum()),'cpuMuscleAgreeAtBoundary':int((ma&valid).sum()),'muscles':[]}
 for i,(k,v,f,er,ar) in enumerate(parts):
  m=ma&valid&(ID==i);vis=red&valid&(ID==i);fi=np.unique(indices[i][m]);fv=np.unique(indices[i][vis]);fi=fi[fi>=0];fv=fv[fv>=0]
  if not len(fv):continue
  bad=np.flatnonzero(((er<.5)|(er>2)).any(1)|(ar<.5)|(ar>2));fb=np.intersect1d(fi,bad);vb=np.intersect1d(fv,bad)
  q={'muscle':k,'boundaryPixels':int(m.sum()),'visibleRedPixels':int(vis.sum()),'boundaryOriginalFaces':len(fi),'boundaryBadFaces':len(fb),'visibleBadFaces':len(vb),'boundaryBadPixels':int(np.isin(indices[i][m],fb).sum()),'visibleBadPixels':int(np.isin(indices[i][vis],vb).sum()),'boundaryEdgeRange':[float(er[fi].min()),float(er[fi].max())]if len(fi)else None,'boundaryAreaRange':[float(ar[fi].min()),float(ar[fi].max())]if len(fi)else None,'boundaryFaceIDs':fi.tolist(),'boundaryBadFaceIDs':fb.tolist(),'visibleBadFaceIDs':vb.tolist()};row['muscles'].append(q)
 row['muscles'].sort(key=lambda q:-q['boundaryPixels']);rows.append(row);print({k:v for k,v in row.items()if k!='muscles'},[(r['muscle'],r['boundaryPixels'],r['boundaryBadFaces'],r['visibleBadFaces'])for r in row['muscles']],flush=True)
 (OUT/'visible-boundary0530.json').write_text(json.dumps({'scope':'Actual color-adjacent red pixels with CPU frontmost muscle only; not GPU semantic or anatomical proof. Source face and edge ratio diagnostics.','rows':rows,'releaseReady':False},indent=2))
