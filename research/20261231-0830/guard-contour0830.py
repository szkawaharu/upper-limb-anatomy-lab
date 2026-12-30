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

import sys
tag=sys.argv[1];D0=Path('work0830/results/guard-final');DS=old.copy()
for k in ['v60DeltAnt','v60DeltMid','v60DeltPost']:
 F=np.fromfile(O/f'{k}-faces.u32','<u4').reshape(-1,3);V=np.fromfile(O/f'{k}-groupLift.f32','<f4').reshape(-1,3);DS[names.index(k)]=raster(V,F,roi,c)[1]
save('groupLift-baseline',DS);base=np.argmax(DS,axis=0);valid=np.isfinite(DS.max(0));baseB=(base<3)&valid;right=np.where(valid,np.arange(valid.shape[1])[None,:],-1).max(1)
k='v60DeltMid';F=np.fromfile(O/f'{k}-faces.u32','<u4').reshape(-1,3);V=np.fromfile(D0/f'{tag}.f32','<f4').reshape(-1,3);DS[names.index(k)]=raster(V,F,roi,c)[1];now=np.isfinite(DS.max(0));ind=np.argmax(DS,axis=0);bn=(ind<3)&now;rr=np.where(now,np.arange(now.shape[1])[None,:],-1).max(1);diff=right-rr
row={'tag':tag,'foregroundRemoved':int((valid&~now).sum()),'foregroundAdded':int((now&~valid).sum()),'bonePixels':int(bn.sum()),'newBonePixels':int((bn&~baseB).sum()),'removedBonePixels':int((baseB&~bn).sum()),'rightMaxShrink':int(diff.max()),'rightMaxGrow':int(-diff.min()),'rowsShrinkOver2':int((diff>2).sum()),'rowsGrowOver2':int((diff<-2).sum())};print(row,flush=True);save(tag,DS);(D0/f'{tag}-CPU-contour.json').write_text(json.dumps(row,indent=2))
