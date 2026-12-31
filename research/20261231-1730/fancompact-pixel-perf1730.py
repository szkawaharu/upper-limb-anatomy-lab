"""Actual raw matched WebKit image comparison and measured render/finish
times; few one-shot measurements, not device FPS, swipe latency or a
release gate. Bone color is a proxy only."""
from pathlib import Path
import json,hashlib,numpy as np
from PIL import Image,ImageDraw
D=Path('../grid1730/fancompact-actual');P=Path('../grid1400/actual-fancompact-105-1700');r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));assert r['complete']and len(r['frames'])==11
H=lambda b:hashlib.sha256(b).hexdigest()
frames=[]
for i,q in enumerate(r['frames']):
 a=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(a[::-1].tobytes())==q['capture']['sha'];frames.append(a)
rows=[];M=Image.new('RGB',(4*370,2*335),'white');dr=ImageDraw.Draw(M)
for k,yaw in enumerate([315,270]):
 ix=4*k;f=frames[ix+1];bg=f[0,-1,:3];baseBg=(f[:,:,:3]==bg).all(2)
 for j,name in [(2,'fan'),(3,'preserved')]:
  a=frames[ix+j];d=np.abs(a[:,:,:3].astype(int)-f[:,:,:3].astype(int));mx=d.max(2);changed=mx>0;xx,yy=np.where(changed);diff=mx[changed]
  r0=r['frames'][ix+1];q=r['frames'][ix+j];newBg=(a[:,:,:3]==bg).all(2)
  rows.append(dict(yaw=yaw,mode=name,totalPixels=len(mx.ravel()),changedPixels=int(changed.sum()),changedPercent=float(100*changed.mean()),meanAbsChannel=float(d.mean()),maxChannelAmongChanged=int(diff.max(initial=0)),p50MaxChannelAmongChanged=float(np.percentile(diff,50)),p95MaxChannelAmongChanged=float(np.percentile(diff,95)),over5=int((mx>5).sum()),over15=int((mx>15).sum()),over30=int((mx>30).sum()),backgroundMaskDiff=int((newBg!=baseBg).sum()),renderJsMs=q['capture']['js'],fullRenderJsMs=r0['capture']['js'],finishMs=q['capture']['finish'],fullFinishMs=r0['capture']['finish'],captureElapsedMs=q['captureElapsedMs'],fullCaptureElapsedMs=r0['captureElapsedMs']))
  gray=np.minimum(mx*8,255).astype('uint8');im=Image.fromarray(gray,'L').convert('RGB');im.thumbnail((370,310));M.paste(im,((j)*370,k*335+20));dr.text((j*370+3,k*335+4),f'{yaw} {name} abs diff x8',fill='black')
 for j in [0,1]:
  a=frames[ix+j];im=Image.fromarray(a).convert('RGB');im.thumbnail((370,310));M.paste(im,(j*370,k*335+20));dr.text((j*370+3,k*335+4),f'{yaw} '+['stock','full'][j],fill='black')
M.save(D/'fancompact-diff1730.jpg',quality=94)
mesh={x['mode']:dict(vertices=x['vertices'],faces=x['faces'],gpuBufferBytes=x['vertices']*36+x['faces']*12)for x in m['rows']}
rec=dict(scope=__doc__,rows=rows,mesh=mesh,rawFrameCount=11,artifact=18317015068,archiveSHA='b55cc3290afd8e7c7c89898cc52d0af2c274b4ec0acb0241258ee05a5c4ff3e8',releaseReady=False)
(D/'fancompact-pixel-perf1730.json').write_text(json.dumps(rec,indent=2));print(json.dumps(rec,indent=2))
