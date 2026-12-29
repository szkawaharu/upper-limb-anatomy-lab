from pathlib import Path as P
from PIL import Image,ImageOps,ImageDraw
import json,hashlib,base64
H=lambda b:hashlib.sha256(b).hexdigest()
D=next(x.parent for x in P('/tmp/visual1500').rglob('receipt.json'));rr=json.load(open(D/'receipt.json'));assert rr['complete'] and not rr['errors']
O=P('test-results/v077-axial-screw-review1500');O.mkdir(parents=True,exist_ok=True)
variants=['ordinary','screwRaw','screwUnion','shapeBiasUnion'];modes=['normal','full','solo-pec']
W,Hh=280,480;out=Image.new('RGB',(W*len(variants),Hh+28),(250,250,250));d=ImageDraw.Draw(out)
for i,k in enumerate(variants):
 row=next(x for x in rr['frames']if x['tag']==k);p=D/(k+'-normal.png');assert H(p.read_bytes())==row['shots']['normal']['pngSHA'];im=Image.open(p).convert('RGB');im.thumbnail((W,Hh));out.paste(im,(i*W+(W-im.width)//2,28));d.text((i*W+8,6),k,fill=(0,0,0))
p=O/'review.jpg';out.save(p,quality=80,optimize=True)
print('AXIAL_VISUAL_REVIEW_SHA',H(p.read_bytes()),flush=True)
b=base64.b64encode(p.read_bytes()).decode()
for i in range(0,len(b),8000):print('REVIEW_B64',i//8000,b[i:i+8000],flush=True)
