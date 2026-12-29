"""Independent visible full body multiview diagnostic; compare actual screen pixels, no anatomical or physical device claim."""
from pathlib import Path as P
import numpy as np,json,hashlib,base64,io
from PIL import Image,ImageDraw
from scipy.ndimage import binary_closing,binary_fill_holes
D=P('test-results/v077-pec-bias-multiview-1400')
r=json.load(open(D/'receipt.json'));assert r['complete']
H=lambda x:hashlib.sha256(x).hexdigest()
def read(f):return np.asarray(Image.open(f).convert('RGB'),dtype=np.int16)
def mask(a,k):
 v=a[:,:,k];return (v>=50)&((v-np.delete(a,k,axis=2).max(2))>=40)
out=Image.new('RGB',(4*370,4*285),'white');draw=ImageDraw.Draw(out);rows=[]
for j,view in enumerate(r['views']):
 tag=view['tag'];fs=view['frames'];assert fs[0]['shots']['normal']['pngSHA']==fs[-1]['shots']['normal']['pngSHA']
 for x in fs:
  for mode,sha in x['shots'].items():assert H((D/(tag+'-'+x['tag']+'-'+mode+'.png')).read_bytes())==sha['pngSHA']
 for i,var in enumerate(['stock','dqs-soft-origin3','threeSurface','shapeBias']):
  full=read(D/(tag+'-'+var+'-full.png'));solo=mask(read(D/(tag+'-'+var+'-solo-pec.png')),0);bone=mask(full,1);visible=mask(full,0);internal=binary_fill_holes(binary_closing(solo,iterations=2))&~solo
  z={'view':tag,'variant':var,'visiblePec':int(visible.sum()),'soloPec':int(solo.sum()),'internalHole':int(internal.sum()),'internalHoleBone':int((internal&bone).sum())};rows.append(z);print('MULTIVIEW_COUNTS',json.dumps(z),flush=True)
  for k,mode in enumerate(['normal','full']):
   im=Image.open(D/(tag+'-'+var+'-'+mode+'.png')).convert('RGB').crop((0,350,660,810));im.thumbnail((360,250));x=i*370;y=(2*j+k)*285;out.paste(im,(x+(370-im.width)//2,y+26));draw.text((x+5,y+4),tag+' '+var+' '+mode,fill='black')
out.save(D/'multiview.jpg',quality=91);(D/'comparison.json').write_text(json.dumps({'rows':rows,'scope':__doc__,'releaseReady':False},indent=2))
im=out.copy();im.thumbnail((1250,960));buf=io.BytesIO();im.save(buf,format='JPEG',quality=80);raw=buf.getvalue();print('MULTIVIEW_THUMB_SHA',H(raw));b64=base64.b64encode(raw).decode()
for i in range(0,len(b64),4096):print('MULTIVIEW_THUMB_CHUNK',i//4096,b64[i:i+4096])
