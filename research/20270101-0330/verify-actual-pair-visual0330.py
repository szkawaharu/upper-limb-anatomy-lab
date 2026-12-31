"""Shared ordinary WebKit verification of distinct research-only pairs:
three-muscle raw/LOD, broad lower raw/LOD, and same full-body deltoid freeze.
Each payload manifest and raw frame hash are checked; exact return and
same rig/camera/visibility; individual structure IDs distinguish changes.
No physical device, clinical or release acceptance implied."""
from pathlib import Path
import json,hashlib,numpy as np,gzip,sys
from PIL import Image,ImageDraw
from scipy.ndimage import binary_dilation
P=Path(sys.argv[1]);Q=Path(sys.argv[2]);phase=sys.argv[3];G=Path('../grid0330');R=Path('research/20270101-0330');H=lambda b:hashlib.sha256(b).hexdigest()
if phase=='three':
 expected=Path('research/20270101-0300/trap-three-high-visual-manifest0300.json');angles=[135];yaws=[45,90,135,180,225,315];targets=['v59TrapUpper','v59TrapMiddle','v59TrapLower'];modes=lambda a:['raw135','lod135'];nam=lambda a,y,m,p:f'visible-{y}-{m}-{p}';count=26;uploads=8
elif phase=='residual':
 expected=R/'lower-residual-payload-manifest0330.json';angles=[30,60,90,171];yaws=[0,315];targets=['v59TrapLower'];modes=lambda a:[f'raw{a}',f'lod{a}'];nam=lambda a,y,m,p:f'visible-{a}-{y}-{m}-{p}';count=40;uploads=8
else:
 assert phase=='freeze';expected=R/'deltoid-freeze-coupled-visual-manifest0330.json';angles=[135];yaws=[45,90,315,0];targets=['v60DeltMid','v60DeltPost'];modes=lambda a:['base135','freeze135'];nam=lambda a,y,m,p:f'visible-{y}-{m}-{p}';count=18;uploads=7
r=json.load(open(P/'receipt.json'));w=json.load(open(P/'watchdog.json'));assert r['complete'] and len(r['frames'])==count and not r['errors']and w['state']=='renderer-exited-zero';assert json.load(open(Q/'manifest.json'))==json.load(open(expected));assert len(json.load(open(P/'normal-proof-actual0330.json'))['rows'])==uploads
legend=r['legend'];assert len(legend)==len(set(tuple(x)for x in legend.values()));names=list(legend);rgb=np.array([legend[k]for k in names],'u4');codes=(rgb[:,0]<<16)|(rgb[:,1]<<8)|rgb[:,2];lut=np.full(1<<24,-1,'i2');lut[codes]=np.arange(len(names),dtype='i2');ix={k:i for i,k in enumerate(names)};frames={f['name']:f for f in r['frames']}
def img(n):
 a=np.asarray(Image.open(P/(n+'.png')).convert('RGBA'));assert H(a[::-1].tobytes())==frames[n]['capture']['sha'];return a
def ids(im):
 z=im[:,:,:3].astype('u4');return lut[(z[:,:,0]<<16)|(z[:,:,1]<<8)|z[:,:,2]]
for n,x in frames.items():
 img(n);assert x['fullPose']['elev']==x['angle'] and x['fullPose']['plane']==90 and len(x['visible'])==17 and x['capture']['err']==0 and not x['capture']['software'] and not x['capture']['webgl2'] and x['guard'] and len(x['draws'])==(1 if phase=='residual'else 5)
rows=[]
mont=Image.new('RGB',(3*370,330*len(angles)*len(yaws)),'white');draw=ImageDraw.Draw(mont);j=0
for a in angles:
 m=modes(a);first=yaws[0]
 for mode in m:assert np.array_equal(img(nam(a,first,mode,'normal')),img(nam(a,first,mode,'return')))
 for y in yaws:
  A,B=[img(nam(a,y,mode,'normal'))for mode in m];ia,ib=[ids(img(nam(a,y,mode,'identifier')))for mode in m]
  for ps in ['normal','identifier']:
   f=[frames[nam(a,y,mode,ps)]for mode in m];assert f[0]['camera']==f[1]['camera']and f[0]['bones']==f[1]['bones']and f[0]['fullPose']==f[1]['fullPose']and f[0]['visible']==f[1]['visible']
  mt={};union=np.zeros(ia.shape,bool);actual=np.any(A[:,:,:3]!=B[:,:,:3],axis=2);delta=B[:,:,:3].copy()
  for k in targets:
   i=ix['muscle:right:'+k];p=ia==i;q=ib==i;u=p|q;union|=u;mt[k]=dict(before=int(p.sum()),after=int(q.sum()),added=int((q&~p).sum()),removed=int((p&~q).sum()),intersection=int((p&q).sum()),union=int(u.sum()),iou=float((p&q).sum()/u.sum())if u.any()else None);delta[p&~q]=[255,75,60];delta[q&~p]=[50,255,90]
  bones={}
  for k in names:
   if not k.startswith('bone:'):continue
   p=ia==ix[k];q=ib==ix[k]
   if (p^q).any():bones[k]=dict(before=int(p.sum()),after=int(q.sum()),removed=int((p&~q).sum()),added=int((q&~p).sum()))
  row=dict(angle=a,yaw=y,muscles=mt,bones=bones,changedNormal=int(actual.sum()),changedOutside1pxTargetBand=int((actual&~binary_dilation(union,iterations=1)).sum()));rows.append(row);print(row,flush=True)
  for i,(label,x) in enumerate([(m[0],A),(m[1],B),('ID delta',delta)]):
   im=Image.fromarray(x[:,:,:3]);im.thumbnail((370,310));mont.paste(im,(i*370,j*330+20));draw.text((i*370+5,j*330+4),f'{a} / {y} {label}',fill='black')
  j+=1
mont.save(G/f'{phase}-actual-pair-montage0330.jpg',quality=90)
proof=dict(scope=__doc__,phase=phase,frames=count,allRawHashVerified=True,exactPayload=True,returnNormalExact=True,normalRows=uploads,rows=rows,releaseReady=False);(G/f'{phase}-actual-pair-proof0330.json').write_text(json.dumps(proof,indent=2));(G/f'{phase}-actual-pair-receipt0330.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),mtime=0))
