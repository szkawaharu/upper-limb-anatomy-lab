"""CPU same camera source labels for new shoulder articular pose.
Use semantic bone/muscle raster, not actual browser pixels or clinical coverage."""
from pathlib import Path
import numpy as np,json,gzip
from scipy.spatial.transform import Rotation as R
from PIL import Image
D=Path('work0330');P=Path('/tmp/gh-composite-stock0830');O=Path('work0830/results/lift');S=.00555
src=(D/'repo/research/20261231-0330/shoulder-source0330.py').read_text();exec(src[src.index('def basis('):src.index("boneIds={'scapula'")])
r=json.load(gzip.open(D/'repo/research/20261231-0800/gh-composite-receipt0800.json.gz'));c=r['rows'][2]['camera'];bones=json.load(open('work0830/results/composite-input0830.json'))['rows'][0]['bones'];roi=(290,100,520,300)
rec=json.load(open(P/'receipt.json'));assert rec['allPassed'];source=rec['source'];names=[];layers=[];B=Path('work0700/results/shoulder-rig-bones')
for k in ['scapula','clavicle','humerus']:
 q=bones[k];X=np.fromfile(B/f'{k}-rest.f32','<f4').reshape(-1,3);F=np.fromfile(B/f'{k}-faces.u32','<u4').reshape(-1,3);V=(R.from_quat(q['q']).apply(X.astype(float)-q['rest'])+q['p']).astype('<f4')
 names.append(k);layers.append(raster(V,F,roi,c))
for p in source:
 k=p['id'];F=np.fromfile(P/'reference'/f'{k}-faces.bin','<u4').reshape(-1,3);V=np.fromfile(P/f'{k}-p90-a135-ax0-compositeSelected.f32','<f4').reshape(-1,3)
 names.append(k);layers.append(raster(V,F,roi,c))
old=np.stack([x[1]for x in layers]);base=np.argmax(old,axis=0);valid=np.isfinite(old.max(0));baseB=(base<3)&valid;right=np.where(valid,np.arange(valid.shape[1])[None,:],-1).max(1)
print('BASE_BONES',int(baseB.sum()),{k:int(((base==i)&valid).sum())for i,k in enumerate(names[:3])},flush=True)
palette=np.array([[230,220,170],[190,170,140],[250,240,190]]+[[int(85+8*(i%8)),int(35+5*(i%5)),int(50+7*(i%7))]for i in range(17)]+[[0,0,0]],dtype=np.uint8)
palette[names.index('v60DeltMid')]=[230,50,100];palette[names.index('v60DeltAnt')]=[230,120,50];palette[names.index('v60DeltPost')]=[180,30,220]
def save(img,d):
 q=np.where(np.isfinite(d.max(0)),np.argmax(d,axis=0),len(names));Image.fromarray(palette[q]).resize((460,400)).save(O/f'cpu-{img}.png')
save('coherent-stock',old)

from collections import Counter
# Compare CPU semantic label map against actual pixels for coherent stock;
# actual raw screenshot used only as coarse class match, not semantic truth.
im=np.array(Image.open('work0830/raw-ci/raw-1.png').convert('RGBA'))[roi[1]:roi[3],roi[0]:roi[2]]
rr,gg,bb=np.moveaxis(im[:,:,:3].astype(float),-1,0);beige=(rr>=gg)&(gg>=bb)&(gg>70)&(gg>rr*.70)&(bb>gg*.60)
bg=np.array(Image.open('work0830/raw-ci/raw-1.png').convert('RGBA'))[30,700,:3].astype(int);fg=np.any(np.abs(im[:,:,:3].astype(int)-bg)>4,axis=2)
rows=[]
for iy,x in enumerate(right):
 if x<0:continue
 k=int(base[iy,x]);f=int(layers[k][0][iy,x]);b=layers[k][2][iy,x];row={'pixel':[int(iy+roi[1]),int(x+roi[0])],'layer':names[k],'faceID':f,'bary':b.tolist(),'actualFgAtCpuEdge':bool(fg[iy,x])}
 if k>=3:
  F=np.fromfile(P/'reference'/f'{names[k]}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(P/'reference'/f'{names[k]}-weights.bin','<f4');row.update(sourceVertexIDs=F[f].tolist(),weights=w[F[f]].tolist())
 rows.append(row)
# Separate lower shoulder contour within ROI; full source limb extends outside upper crop.
summary={str(lo)+'-'+str(hi):dict(Counter(q['layer']for q in rows if lo<=q['pixel'][0]<hi))for lo,hi in [(100,300),(100,160),(160,220),(220,300)]}
out={'scope':'CPU same-body semantic contour attribution, compared to actual screenshot coarse foreground and beige class. Body parts outside these 3 bones/17 muscles not rasterized. Does not prove cause of visible flap.','roi':roi,'cpuBonePixels':int(baseB.sum()),'actualBeigePixels':int(beige.sum()),'cpuBoneBeigeOverlap':int((baseB&beige).sum()),'cpuForegroundOverlap':int((valid&fg).sum()),'cpuForeground':int(valid.sum()),'actualForeground':int(fg.sum()),'rightLayerCounts':summary,'rows':rows,'releaseReady':False}
print(summary,flush=True)
(O/'contour-attribution0830.json').write_text(json.dumps(out,indent=2))
