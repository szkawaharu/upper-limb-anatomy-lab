"""Matched ordinary WebKit CPU renders of stock, prior qualified chart, and
new strong 17-knot candidate. Actual image-region bone-colored pixel counts,
not anatomical area or physical acceptance."""
from pathlib import Path as P
import json,hashlib,numpy as np,zipfile
from PIL import Image,ImageDraw
W=P('recovery1228-0800/work');W7=P('recovery1228-0700/work');O=W/'short-fade-visual';O.mkdir(exist_ok=True);S=W/'lat-stock';D=W/'lat-source';H=lambda b:hashlib.sha256(b).hexdigest();p=W/'short-fade-visual-0800.zip';assert hashlib.file_digest(p.open('rb'),'sha256').hexdigest()=='789311889d8ec83c46b013dae9e372672f71055ffa7b83b46fde696e2652ee8e'
with zipfile.ZipFile(p)as z:
 for n in z.namelist():
  assert '/'not in n and '..'not in n;(O/n).write_bytes(z.read(n))
r=json.loads((O/'receipt.json').read_text());assert r['complete']and not r['errors']and len(r['frames'])==3;F=np.fromfile(D/'v59Lat-faces.bin','<u4').reshape(-1,3);rr=json.loads((S/'receipt.json').read_text());poses={x['angle']:x for x in rr['poses']};ids=[4367,4435,4436,4437,4438,4796,4893,4894,42348,42717,42718,42770,43146,43147,43148,43149,43418,43419,43702]
bone=lambda x:(x[:,:,0]-x[:,:,2]>30)&(x[:,:,1]-x[:,:,2]>15)&(x[:,:,0]>80)
results=[];crops=[]
for f in r['frames']:
 ims={};meta=f['stock'];e=f['angle'];y=f['yaw'];assert f['stock']['pv']==f['candidate']['pv']==f['parent']['pv']
 for k in ['stock','parent','candidate']:
  x=f[k];raw=(O/x['png']).read_bytes();assert H(raw)==x['pngSHA'];ims[k]=np.array(Image.open(O/x['png']).convert('RGB')).astype('i2')
 src=poses[e]['files']['v59Lat'];raw=(S/src['name']).read_bytes();assert H(raw)==src['sha'];verts=np.frombuffer(raw,'<f4').reshape(-1,3).copy();verts[:,0]=-28*.00555-verts[:,0]
 a=ims['stock'];M=np.array(meta['pv']).reshape(4,4).T;v=np.c_[verts,np.ones(len(verts))]@M.T;z=v[:,:2]/v[:,3,None];z=np.c_[((z[:,0]+1)/2)*a.shape[1],((1-z[:,1])/2)*a.shape[0]];im=Image.new('1',(a.shape[1],a.shape[0]));dr=ImageDraw.Draw(im)
 for j in F[ids]:dr.polygon([tuple(x)for x in z[j]],fill=1)
 mask=np.array(im,bool);colors={k:bone(v)&mask for k,v in ims.items()}
 aa,bb,cc=colors['stock'],colors['parent'],colors['candidate']
 row=dict(angle=e,yaw=y,projectedPixels=int(mask.sum()),stockBone=int(aa.sum()),parentBone=int(bb.sum()),candidateBone=int(cc.sum()),removedVsStock=int((aa&~cc).sum()),newVsStock=int((cc&~aa).sum()),removedVsParent=int((bb&~cc).sum()),newVsParent=int((cc&~bb).sum()));results.append(row);print(row,flush=True)
 ys,xs=np.nonzero(mask);pad=15;x0=max(0,int(xs.min())-pad);x1=min(a.shape[1],int(xs.max())+pad);y0=max(0,int(ys.min())-pad);y1=min(a.shape[0],int(ys.max())+pad);wid=x1-x0;hei=y1-y0
 crop=Image.new('RGB',(3*wid,hei+22),'white')
 for i,k in enumerate(['stock','parent','candidate']):
  crop.paste(Image.fromarray(ims[k][y0:y1,x0:x1].astype('uint8')),(i*wid,22));ImageDraw.Draw(crop).text((i*wid+4,3),k,fill='black')
 crop.save(O/f'crop-{e}-{y}.png');crops.append(crop)
full=Image.new('RGB',(max(c.width for c in crops),sum(c.height for c in crops)),'white');offset=0
for c in crops:full.paste(c,(0,offset));offset+=c.height
full.save(O/'review.png')
(W/'short-fade-visual-analysis.json').write_text(json.dumps(dict(scope=__doc__,artifactSHA=hashlib.file_digest(p.open('rb'),'sha256').hexdigest(),receiptSHA=H((O/'receipt.json').read_bytes()),sources=r['sources'],frames=results,releaseReady=False),indent=2))
