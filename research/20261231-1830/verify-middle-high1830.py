"""Independent actual same-body WebKit high middle comparison. Same rig,
camera and all muscles, raw pixel verification, exact repeat and fallback.
A beige proxy is not semantic tissue measurement or release acceptance."""
from pathlib import Path
import hashlib,json,sys,numpy as np
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-proof-middle-high1830.json'));assert r['complete']and len(r['frames'])==23 and len(n['rows'])==3 and not r['errors']
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];A=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(A[::-1].tobytes())==c['sha']and A.shape==(c['h'],c['w'],4)and c['err']==0 and not c['software']and not c['webgl2']and len(x['visible'])==17
 if x['angle'] in [135,171]:assert x['guard'] and all(np.max(np.abs(np.array(x['bones'][b][k])-np.array(v)))<=1e-12 for b,o in m['rig'][str(x['angle'])].items() for k,v in o.items())
 else:assert not x['guard']and not x['draws']
 frames.append(A)
assert np.array_equal(frames[3],frames[20])and np.array_equal(frames[21],frames[22])
def beige(im):
 R,G,B=np.moveaxis(im[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[];M=Image.new('RGB',(4*350,5*312),'white');dr=ImageDraw.Draw(M)
for i,(a,yaw)in enumerate([(135,315),(135,270),(135,45),(135,0),(171,315)]):
 ix=4*i;f=frames[ix+1];bg=f[0,-1,:3];fb=beige(f);r0=r['frames'][ix+1];baseBg=(f[:,:,:3]==bg).all(2)
 for j,mode in enumerate(['stock','upper','both','guardboth']):
  q=r['frames'][ix+j];A=frames[ix+j];assert(q['angle'],q['yaw'],q['mode'])==(a,yaw,mode)
  for k in ['camera','bones','fullPose','visible']:assert q[k]==r0[k]
  assert len(q['draws'])==[0,1,2,2][j]
  d=np.abs(A[:,:,:3].astype(int)-f[:,:,:3].astype(int));bb=beige(A);row=dict(angle=a,yaw=yaw,mode=mode,beigeProxy=int(bb.sum()),newBeigeVsUpper=int((bb&~fb).sum()),removedBeigeVsUpper=int((fb&~bb).sum()),changedPixels=int((d.max(2)>0).sum()),backgroundMaskDiff=int((((A[:,:,:3]==bg).all(2))!=baseBg).sum()))
  if yaw==315:
   roi=(slice(130,280),slice(315,470));row.update(roiBeige=int(bb[roi].sum()),roiNew=int((bb&~fb)[roi].sum()),roiRemoved=int((fb&~bb)[roi].sum()))
  rows.append(row);im=Image.fromarray(A).convert('RGB');im.thumbnail((350,292));M.paste(im,(j*350,i*312+20));dr.text((j*350+3,i*312+4),f'{a}/{yaw} {mode}',fill='black')
M.save(D/'middle-high-actual-montage1830.jpg',quality=94);(D/'middle-high-actual-proof1830.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,rawFramesVerified=23,normalRows=3,sameBodyRigCamera=True,exactReturnAndGuard=True,releaseReady=False),indent=2));print(rows)
