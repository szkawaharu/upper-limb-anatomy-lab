""" independently check actual WebKit raw RGBA/frame pose/rig/guard;
eight matched yaw views. Beige is only color proxy, not bone segmentation."""
from pathlib import Path
import hashlib,json,sys,numpy as np
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-yaws-105-1700.json'));assert r['complete']and not r['errors']and len(r['frames'])==19 and len(n['rows'])==2
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];a=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and a.shape==(c['h'],c['w'],4)and c['err']==0 and not c['software']and not c['webgl2']and len(x['visible'])==17
 if x['angle']==105:assert x['guard'] and all(np.max(np.abs(np.array(x['bones'][b][k])-np.array(v)))<=1e-12 for b,o in m['rig']['105'].items() for k,v in o.items())
 else:assert not x['guard']and not x['draws']
 frames.append(a)
assert np.array_equal(frames[1],frames[16])and np.array_equal(frames[17],frames[18])
M=Image.new('RGB',(2*360,8*315),'white');d=ImageDraw.Draw(M);rows=[]
for i,yaw in enumerate([315,270,225,180,135,90,45,0]):
 a,b=r['frames'][2*i:2*i+2];assert (a['angle'],a['yaw'],a['mode'])==(105,yaw,'stock') and (b['angle'],b['yaw'],b['mode'])==(105,yaw,'combined')
 for k in ['camera','bones','fullPose','visible']:assert a[k]==b[k]
 assert len(a['draws'])==0 and len(b['draws'])==2
 im0,im1=frames[2*i:2*i+2];change=np.any(im0!=im1,axis=2);yy,xx=np.where(change)
 for j,im in enumerate([im0,im1]):
  u=Image.fromarray(im).convert('RGB');u.thumbnail((360,295));M.paste(u,(j*360,i*315+20));d.text((j*360+4,i*315+4),f'105/{yaw} '+('stock'if j==0 else 'adaptive'),fill='black')
 rows.append(dict(angle=105,yaw=yaw,changedPixels=int(change.sum()),changedBounds=[int(xx.min()),int(yy.min()),int(xx.max()),int(yy.max())]if len(xx) else None))
M.save(D/'yaws-105-montage1700.jpg',quality=92);(D/'yaws-105-proof1700.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,rawFramesVerified=19,normalRows=2,sameBodyRigCamera=True,exactReturnAndGuard=True,releaseReady=False),indent=2));print(rows)
