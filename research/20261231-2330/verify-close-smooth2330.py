"""Independent actual posterior deltoid high135 comparison over four
views, same body/rig/owner-preserving trapezius H4 reference. No real
device or release evaluation; beige and silhouette are image proxies."""
from pathlib import Path
import hashlib,json,sys,numpy as np
from PIL import Image,ImageDraw
D=Path(sys.argv[1]);P=Path(sys.argv[2]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-proof-close-smooth2330.json'));assert r['complete']and len(r['frames'])==15 and len(n['rows'])==6 and not r['errors']
H=lambda b:hashlib.sha256(b).hexdigest();frames=[]
for i,x in enumerate(r['frames']):
 c=x['capture'];A=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(A[::-1].tobytes())==c['sha']and A.shape==(c['h'],c['w'],4)and c['err']==0 and not c['software']and not c['webgl2']and len(x['visible'])==17
 if x['angle']==135:assert x['guard']and all(np.max(np.abs(np.array(x['bones'][b][k])-np.array(v)))<=1e-12 for b,o in m['rig']['135'].items()for k,v in o.items())
 else:assert not x['guard']and not x['draws']
 frames.append(A)
assert np.array_equal(frames[0],frames[8])and np.array_equal(frames[9],frames[10])
def beige(im):
 R,G,B=np.moveaxis(im[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[];M=Image.new('RGB',(2*350,4*312),'white');dr=ImageDraw.Draw(M)
regions={315:((slice(75,315),slice(300,525)),(130,255)),0:((slice(65,320),slice(260,535)),(100,260)),45:((slice(70,340),slice(270,570)),(110,265))}
for j,yaw in enumerate([315,270,45,0]):
 i=2*j;f=frames[i];r0=r['frames'][i];bg=f[0,-1,:3];B=beige(f);mask=np.any(f[:,:,:3]!=bg,axis=2)
 for k,mode in enumerate(['joint','candidate']):
  A=frames[i+k];q=r['frames'][i+k];assert (q['angle'],q['yaw'],q['mode'])==(135,yaw,mode)and len(q['draws'])==4
  for key in ['camera','bones','fullPose','visible']:assert q[key]==r0[key]
  d=np.abs(A[:,:,:3].astype(int)-f[:,:,:3].astype(int));bb=beige(A);am=np.any(A[:,:,:3]!=bg,axis=2);row=dict(yaw=yaw,mode=mode,beigeProxy=int(bb.sum()),newBeige=int((bb&~B).sum()),removedBeige=int((B&~bb).sum()),changedPixels=int((d.max(2)>0).sum()),newForeground=int((am&~mask).sum()),removedForeground=int((mask&~am).sum()))
  if yaw in regions:
   roi,yr=regions[yaw];start=roi[1].start;row.update(tipX=int(max(max(np.flatnonzero(am[y,roi[1]]),default=-1)+start for y in range(*yr))),roiBeige=int(bb[roi].sum()))
  rows.append(row);im=Image.fromarray(A).convert('RGB');im.thumbnail((350,292));M.paste(im,(k*350,j*312+20));dr.text((k*350+3,j*312+4),f'{yaw} {mode}',fill='black')
M.save(D/'close-smooth-standard-montage2330.jpg',quality=94);(D/'close-smooth-standard-proof2330.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,rawFrames=11,normalRows=6,sameBodyRigCamera=True,exactReturnAndGuard=True,releaseReady=False),indent=2));print(rows)


# Four additional close-up frames isolate crease adjustment versus exact residual.
z=[];M=Image.new('RGB',(2*370,2*340),'white');dr=ImageDraw.Draw(M)
for j,yaw in enumerate([45,0]):
 i=11+j*2;a,b=r['frames'][i:i+2];assert(a['angle'],a['yaw'],a['mode'],a['close'])==(135,yaw,'joint',True);assert(b['angle'],b['yaw'],b['mode'],b['close'])==(135,yaw,'candidate',True)
 for key in ['camera','bones','fullPose','visible']:assert a[key]==b[key]
 assert a['camera']['target']==[.84391375,1.88301677,.36147245] and a['camera']['zoom']==.8
 for k in range(2):
  im=Image.fromarray(frames[i+k]).convert('RGB');im.thumbnail((370,312));M.paste(im,(k*370,j*340+22));dr.text((k*370+4,j*340+4),f'{yaw} {r["frames"][i+k]["mode"]}',fill='black')
 A,B=frames[i],frames[i+1];diff=np.abs(A[:,:,:3].astype(int)-B[:,:,:3].astype(int));ab=beige(A);bb=beige(B);z.append(dict(yaw=yaw,closeCamera=a['camera'],changedPixels=int((diff.max(2)>0).sum()),beigeBefore=int(ab.sum()),beigeAfter=int(bb.sum()),newBeige=int((bb&~ab).sum()),removedBeige=int((ab&~bb).sum())))
M.save(D/'close-smooth-close-montage2330.jpg',quality=94);(D/'close-smooth-close-proof2330.json').write_text(json.dumps(dict(scope='Actual same-model close view, matched combined baseline versus new close-up smoothing map, no clinical or physical-device claim',rows=z,rawFrames=15,normalRows=6,sameBodyRigCamera=True,exactReturnAndGuard=True,releaseReady=False),indent=2));print(z)
