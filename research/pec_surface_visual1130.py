"""Independent actual same-camera pixel counts and full visual contact sheet."""
from pathlib import Path as P
import numpy as np,json
from PIL import Image,ImageDraw
from scipy.ndimage import binary_erosion,binary_closing,binary_fill_holes
D=P('test-results/v077-pec-surface-visual-1130');G=P('/tmp/gap1030');G=next(x.parent for x in G.rglob('receipt.json'));r=json.load(open(D/'receipt.json'));assert r['complete']
def read(d,tag):return np.asarray(Image.open(d/(tag+'.png')).convert('RGB'),dtype=np.int16)
def mask(a,k):
 v=a[:,:,k];return (v>=50)&((v-np.delete(a,k,axis=2).max(2))>=40)
raw=binary_erosion(mask(read(G,'neutral-raw-pec'),0),iterations=3)
stock=read(D,'stock-normal');ordinary=read(D,'ordinary-normal');restore=read(D,'restore-normal');assert np.array_equal(ordinary,restore)
rows=[];out=Image.new('RGB',(4*510,2*385),'white');draw=ImageDraw.Draw(out)
for i,tag in enumerate(["stock","dqs-soft-origin3","dist2soft1p5","surfaceSmooth"]):
 full=read(D,tag+'-full');solo=mask(read(D,tag+'-solo-pec'),0);visible=mask(full,0);bone=mask(full,1);internal=binary_fill_holes(binary_closing(solo,iterations=2))&~solo
 rec={'variant':tag,'sourceInteriorBone':int((raw&bone).sum()),'boneInSourceButNoSolo':int((raw&bone&~solo).sum()),'isolatedHole':int(internal.sum()),'isolatedHoleBone':int((internal&bone).sum()),'visiblePec':int(visible.sum()),'normalChangedVsStockCPU':int(np.any(read(D,tag+'-normal')!=stock,axis=2).sum()),'ordinaryVsStockCPU':int(np.any(ordinary!=stock,axis=2).sum())};rows.append(rec);print('FIELD_VISUAL_COUNTS',json.dumps(rec))
 for j,mode in enumerate(['normal','full']):
  im=Image.open(D/(tag+'-'+mode+'.png')).convert('RGB').crop((0,350,660,810));im.thumbnail((500,350));x=i*510;y=j*385;out.paste(im,(x+(510-im.width)//2,y+27));draw.text((x+8,y+4),tag+' '+mode,fill='black')
out.save(D/'field-visual-shoulder.jpg',quality=92);(D/'comparison.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
