"""Independent raw frame and same-geometry/camera comparison on completed
actual Chromium/WebKit frames only. Distinguish partial comparison from
full return/unsupported guard, and browser from physical device."""
from pathlib import Path
import hashlib,json,sys,numpy as np
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-proof-alpha5-partial2130.json'));assert len(n['rows'])==6 and len(r['frames'])>=2 and not r['errors']
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];A=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(A[::-1].tobytes())==c['sha']and A.shape==(c['h'],c['w'],4)and c['err']==0 and not c['software']and not c['webgl2']and len(x['visible'])==17
 if x['angle']==135:assert x['guard']and all(np.max(np.abs(np.array(x['bones'][b][k])-np.array(v)))<=1e-12 for b,o in m['rig']['135'].items()for k,v in o.items())
 else:assert not x['guard']and not x['draws']
 frames.append(A)
def beige(im):
 R,G,B=np.moveaxis(im[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[];pairs=min(4,len(frames)//2);M=Image.new('RGB',(2*350,pairs*312),'white');dr=ImageDraw.Draw(M)
regions={315:((slice(75,315),slice(300,525)),(130,255)),0:((slice(65,320),slice(260,535)),(100,260)),45:((slice(70,340),slice(270,570)),(110,265))}
for j,yaw in enumerate([315,270,45,0][:pairs]):
 i=2*j;f=frames[i];r0=r['frames'][i];bg=f[0,-1,:3];B=beige(f);mask=np.any(f[:,:,:3]!=bg,axis=2)
 for k,mode in enumerate(['joint','candidate']):
  A=frames[i+k];q=r['frames'][i+k];assert(q['angle'],q['yaw'],q['mode'])==(135,yaw,mode) and len(q['draws'])==4
  for key in ['camera','bones','fullPose','visible']:assert q[key]==r0[key]
  d=np.abs(A[:,:,:3].astype(int)-f[:,:,:3].astype(int));bb=beige(A);am=np.any(A[:,:,:3]!=bg,axis=2);row=dict(yaw=yaw,mode=mode,beigeProxy=int(bb.sum()),newBeige=int((bb&~B).sum()),removedBeige=int((B&~bb).sum()),changedPixels=int((d.max(2)>0).sum()),newForeground=int((am&~mask).sum()),removedForeground=int((mask&~am).sum()))
  if yaw in regions:
   roi,yr=regions[yaw];start=roi[1].start;row.update(tipX=int(max(max(np.flatnonzero(am[y,roi[1]]),default=-1)+start for y in range(*yr))),roiBeige=int(bb[roi].sum()))
  rows.append(row);im=Image.fromarray(A).convert('RGB');im.thumbnail((350,292));M.paste(im,(k*350,j*312+20));dr.text((k*350+3,j*312+4),f'{yaw} {mode}',fill='black')
complete=r.get('complete',False) and len(frames)==11
if complete:assert np.array_equal(frames[0],frames[8]) and np.array_equal(frames[9],frames[10])
M.save(D/'direct-actual-partial-montage.jpg',quality=94);q=dict(scope=__doc__,rows=rows,rawFrames=len(frames),normalRows=6,complete=complete,exactReturnAndGuard=complete,sameBodyRigCamera=True,releaseReady=False);(D/'direct-actual-partial-proof.json').write_text(json.dumps(q,indent=2));print(q)
