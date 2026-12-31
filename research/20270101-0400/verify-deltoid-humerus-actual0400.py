"""Native ordinary WebKit shoulder-centered visual diagnostic, separate
gap and clearance candidates; exact source uploads, frames, pose/rig and
returns. No actual device, continuous or medical claim."""
from pathlib import Path
import json,hashlib,numpy as np,gzip
from PIL import Image,ImageDraw
G=Path('../grid0400');P=G/'deltoid-humerus-actual-ci';Q=G/'deltoid-humerus-visual-payload';R=Path('research/20270101-0400');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'receipt.json'));w=json.load(open(P/'watchdog.json'));assert r['complete']and len(r['frames'])==27 and not r['errors']and w['state']=='renderer-exited-zero';assert json.load(open(Q/'manifest.json'))==json.load(open(R/'deltoid-humerus-visual-manifest0400.json'));assert len(json.load(open(P/'normal-proof-actual0330.json'))['rows'])==9
legend=r['legend'];assert len(legend)==len(set(tuple(x)for x in legend.values()));names=list(legend);rgb=np.array([legend[k]for k in names],'u4');codes=(rgb[:,0]<<16)|(rgb[:,1]<<8)|rgb[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');ix={k:i for i,k in enumerate(names)};frames={f['name']:f for f in r['frames']}
def img(n):
 a=np.asarray(Image.open(P/(n+'.png')).convert('RGBA'));assert H(a[::-1].tobytes())==frames[n]['capture']['sha'];return a
def ids(im):
 z=im[:,:,:3].astype('u4');return lut[(z[:,:,0]<<16)|(z[:,:,1]<<8)|z[:,:,2]]
modes=['base135','gap135','clear135'];rows=[];yaws=[45,90,315,0];mont=Image.new('RGB',(3*370,330*4),'white');draw=ImageDraw.Draw(mont)
for n,x in frames.items():img(n);assert x['fullPose']['elev']==135 and x['fullPose']['plane']==90 and len(x['visible'])==17 and x['capture']['err']==0 and not x['capture']['software'] and not x['capture']['webgl2'] and x['guard']and len(x['draws'])==5
for m in modes:assert np.array_equal(img(f'visible-45-{m}-normal'),img(f'visible-45-{m}-return'))
for j,y in enumerate(yaws):
 nam=lambda m,p:f'visible-{y}-{m}-{p}';ims={m:img(nam(m,'normal'))for m in modes};I={m:ids(img(nam(m,'identifier')))for m in modes}
 for ps in ['normal','identifier']:
  f=[frames[nam(m,ps)]for m in modes];assert all(x['camera']==f[0]['camera']and x['bones']==f[0]['bones']and x['fullPose']==f[0]['fullPose']and x['visible']==f[0]['visible']for x in f)
 row=dict(yaw=y,candidates={})
 for m in modes[1:]:
  A=I[modes[0]];B=I[m];bones={}
  for k in ['bone:right:humerus','bone:right:scapula','bone:right:clavicle']:
   a=A==ix[k];b=B==ix[k];bones[k]=dict(base=int(a.sum()),candidate=int(b.sum()),removed=int((a&~b).sum()),added=int((b&~a).sum()))
  row['candidates'][m]=dict(bones=bones,changedNormal=int((ims[modes[0]][:,:,:3]!=ims[m][:,:,:3]).any(2).sum()))
 rows.append(row);print(row,flush=True)
 for i,m in enumerate(modes):
  a=Image.fromarray(ims[m][:,:,:3]);a.thumbnail((370,310));mont.paste(a,(i*370,j*330+20));draw.text((i*370+5,j*330+4),f'{y} {m}',fill='black')
mont.save(G/'deltoid-humerus-visual-montage0400.jpg',quality=90)
q=dict(scope=__doc__,frames=27,allRawHashVerified=True,exactPayload=True,returnNormalExact=True,normalRows=9,rows=rows,releaseReady=False);(G/'deltoid-humerus-visual-proof0400.json').write_text(json.dumps(q,indent=2));(G/'deltoid-humerus-visual-receipt0400.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),mtime=0))
