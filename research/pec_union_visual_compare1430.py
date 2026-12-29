"""Independent image comparison for the actual full-body shared outline diagnostic."""
from pathlib import Path as P
import numpy as np,json,hashlib,base64,io
from PIL import Image,ImageDraw
from scipy.ndimage import binary_closing,binary_fill_holes,binary_erosion
D=P('test-results/v077-raw-union-visual-1430');r=json.load(open(D/'receipt.json'));assert r['complete']
H=lambda b:hashlib.sha256(b).hexdigest()
for x in r['frames']:
 for mode,f in x['shots'].items():assert H((D/(x['tag']+'-'+mode+'.png')).read_bytes())==f['pngSHA']
def img(tag):return np.asarray(Image.open(D/(tag+'.png')).convert('RGB'),dtype=np.int16)
def mask(a,k):
 v=a[:,:,k];return (v>=50)&(v-np.delete(a,k,axis=2).max(2)>=40)
a=mask(img('neutralRaw-solo-pec'),0);b=mask(img('neutralUnion-solo-pec'),0)
source=binary_erosion(a,iterations=3)
print('UNION_NEUTRAL_SILHOUETTE',json.dumps({'raw':int(a.sum()),'union':int(b.sum()),'rawOnly':int((a&~b).sum()),'unionOnly':int((b&~a).sum()),'interiorRawMissing':int((source&~b).sum())}),flush=True)
sheet=Image.new('RGB',(4*420,2*350),'white');draw=ImageDraw.Draw(sheet);rows=[]
for i,tag in enumerate(['threeSurfaceRaw','threeSurfaceUnion','shapeBiasRaw','shapeBiasUnion']):
 full=img(tag+'-full');solo=mask(img(tag+'-solo-pec'),0);bone=mask(full,1);visible=mask(full,0);inside=binary_fill_holes(binary_closing(solo,iterations=2))&~solo
 row={'variant':tag,'sourceInteriorBone':int((source&bone).sum()),'visiblePec':int(visible.sum()),'interiorHole':int(inside.sum()),'interiorHoleBone':int((inside&bone).sum())};rows.append(row);print('UNION_VISUAL_COUNTS',json.dumps(row),flush=True)
 for j,mode in enumerate(['normal','full']):
  im=Image.open(D/(tag+'-'+mode+'.png')).convert('RGB').crop((0,350,660,810));im.thumbnail((410,315));x=i*420;y=j*350;sheet.paste(im,(x+(420-im.width)//2,y+26));draw.text((x+5,y+4),tag+' '+mode,fill='black')
sheet.save(D/'union-review.jpg',quality=91);(D/'comparison.json').write_text(json.dumps({'rows':rows,'releaseReady':False},indent=2))
im=sheet.copy();im.thumbnail((1200,700));buf=io.BytesIO();im.save(buf,format='JPEG',quality=82);raw=buf.getvalue();print('UNION_VISUAL_THUMB_SHA',H(raw));s=base64.b64encode(raw).decode()
for i in range(0,len(s),4096):print('UNION_VISUAL_THUMB_CHUNK',i//4096,s[i:i+4096])
