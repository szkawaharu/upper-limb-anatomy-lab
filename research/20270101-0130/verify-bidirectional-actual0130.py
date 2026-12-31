"""Actual WebKit three-anchor candidate: prove raw frames, guard and
decoded payload provenance, unchanged prior deltoids and rig/camera,
normal replay, visible differences against previous actual release-excluded
research baseline. No continuous or physical-device acceptance."""
from pathlib import Path
import json,gzip,numpy as np,hashlib
from PIL import Image,ImageDraw
G=Path('../grid0130');D=G/'bidirectional-a-actual';P=G/'bidirectional-a-CI-payload';prior=Path('../grid0030/midpoint-actual');H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));old=json.load(open(prior/'receipt.json'));n=json.load(open(D/'normal-proof-midpoint0030.json'));w=json.load(open(D/'watchdog.json'));loc=json.load(open(G/'bidirectional-payload/manifest.json'));assert w['state']=='renderer-exited-zero' and r['complete']and not r['errors']and len(r['frames'])==15 and len(n['rows'])==8
assert m==loc
frames=[];previous=[];rows=[]
def beige(a):
 R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
for i,(q,p) in enumerate(zip(r['frames'],old['frames'])):
 c=q['capture'];A=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));B=np.array(Image.open(prior/f'trap-compare-{i}.png').convert('RGBA'));assert H(A[::-1].tobytes())==c['sha'] and H(B[::-1].tobytes())==p['capture']['sha'] and A.shape==(c['h'],c['w'],4)and not c['software']and not c['webgl2']and c['err']==0 and len(q['visible'])==17
 assert q['camera']==p['camera'] and q['bones']==p['bones'] and q['fullPose']==p['fullPose']
 eligible=(q['angle']==135 and q['mode']=='candidate')or(q['angle']==134.5 and q['mode']=='neighbor')or(q['angle']==134.75 and q['mode']=='middle');assert q['guard']==eligible
 if eligible:assert len(q['draws'])==4 and all(np.max(np.abs(np.array(q['bones'][b][k])-np.array(v)))<=1e-12 for b,o0 in m['rig'][str(q['angle'])].items()for k,v in o0.items())
 else:assert not q['draws'] and np.array_equal(A,B)
 db=np.abs(A[:,:,:3].astype(int)-B[:,:,:3].astype(int));rows.append(dict(index=i,angle=q['angle'],yaw=q['yaw'],close=q['close'],guard=eligible,changedPixels=int(np.any(db!=0,axis=2).sum()),maxChannelDiff=int(db.max()),meanChannelDiff=float(db.mean()),beigeProxyBefore=int(beige(B).sum()),beigeProxyAfter=int(beige(A).sum()),captureSHA=c['sha']))
 frames.append(A);previous.append(B)
assert np.array_equal(frames[6],frames[14])and np.array_equal(frames[12],frames[13])
assert r['rigSamples']==old['rigSamples']
M=Image.new('RGB',(365*3,340*2),'white');dr=ImageDraw.Draw(M)
for j,(yaw,i)in enumerate([(45,6),(0,9)]):
 A,B=frames[i],previous[i];df=np.max(np.abs(A[:,:,:3].astype(int)-B[:,:,:3].astype(int)),axis=2);C=A[:,:,:3].copy();C[df>0]=np.minimum(np.array([255,130,25]),25+df[df>0,None]*20)
 for k,img in enumerate([B[:,:,:3],A[:,:,:3],C]):
  im=Image.fromarray(img.astype('u1'));im.thumbnail((360,315));M.paste(im,(k*365,j*340+22));dr.text((k*365+4,j*340+3),f'{yaw} '+['previous actual','bidirectional actual','pixel difference (enhanced)'][k],fill='black')
M.save(G/'bidirectional-a-actual-montage0130.jpg',quality=94)
(G/'bidirectional-a-actual-proof0130.json').write_text(json.dumps(dict(scope=__doc__,rawFrames=15,normalRows=8,exactFallbackAndReturn=True,exactRigSamples=True,exactLocalPayload=True,rows=rows,releaseReady=False),indent=2));(G/'bidirectional-a-actual-receipt0130.json.gz').write_bytes(gzip.compress(json.dumps(r,separators=(',',':')).encode(),mtime=0));print([x for x in rows if x['index']in [6,9]])
