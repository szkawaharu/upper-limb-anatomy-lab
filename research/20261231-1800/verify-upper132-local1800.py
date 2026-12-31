"""Independent raw actual WebKit same-body four-view comparison. Shade
difference, silhouette mask and one-shot render-to-finish statistics,
not real device frame rate, anatomy, or release approval."""
from pathlib import Path
import hashlib,json,sys,numpy as np
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-proof-upper132-local1800.json'));assert r['complete']and len(r['frames'])==15 and len(n['rows'])==3 and not r['errors']
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];a=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and a.shape==(c['h'],c['w'],4)and c['err']==0 and not c['software']and not c['webgl2']and len(x['visible'])==17
 if x['angle']==132:assert x['guard'] and all(np.max(np.abs(np.array(x['bones'][b][k])-np.array(v)))<=1e-12 for b,o in m['rig']['132'].items() for k,v in o.items())
 else:assert not x['guard']and not x['draws']
 frames.append(a)
assert np.array_equal(frames[3],frames[12])and np.array_equal(frames[13],frames[14])
rows=[];M=Image.new('RGB',(4*350,3*312),'white');dr=ImageDraw.Draw(M)
def beige(im):
 R,G,B=np.moveaxis(im[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
for k,yaw in enumerate([315,270,0]):
 ix=4*k;f=frames[ix+1];bg=f[0,-1,:3];baseBg=(f[:,:,:3]==bg).all(2);r0=r['frames'][ix+1];fb=beige(f)
 for j,mode in enumerate(['stock','original','prior','local']):
  q=r['frames'][ix+j];a=frames[ix+j];assert (q['angle'],q['yaw'],q['mode'])==(132,yaw,mode)
  for key in ['camera','bones','fullPose','visible']:assert q[key]==r0[key]
  assert len(q['draws'])==[0,1,1,1][j]
  d=np.abs(a[:,:,:3].astype(int)-f[:,:,:3].astype(int));mx=d.max(2);changed=mx>0;ds=mx[changed];bb=beige(a)
  rows.append(dict(yaw=yaw,mode=mode,changedPixels=int(changed.sum()),meanAbsChannel=float(d.mean()),p95MaxChannelAmongChanged=float(np.percentile(ds,95))if len(ds)else 0.,maxChannel=int(ds.max(initial=0)),over15=int((mx>15).sum()),over30=int((mx>30).sum()),backgroundMaskDiff=int((((a[:,:,:3]==bg).all(2))!=baseBg).sum()),beigeProxy=int(bb.sum()),newBeigeVsFull=int((bb&~fb).sum()),removedBeigeVsFull=int((fb&~bb).sum()),finishMs=q['capture']['finish'],renderJsMs=q['capture']['js'],captureElapsedMs=q.get('captureElapsedMs')))
  im=Image.fromarray(a).convert('RGB');im.thumbnail((350,292));M.paste(im,(j*350,k*312+20));dr.text((j*350+3,k*312+4),f'{yaw} {mode}',fill='black')
M.save(D/'upper132-local-montage1800.jpg',quality=94);(D/'upper132-local-actual-proof1800.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,rawFramesVerified=15,normalRows=3,sameBodyRigCamera=True,exactReturnAndGuard=True,releaseReady=False),indent=2));print(rows)
