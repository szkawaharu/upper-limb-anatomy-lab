"""Independent raw, rig and precise guard verification for grouped measured
samples. Anchor images must be exact to prior corrected actual. This is
not an interpolating motion or physical-device acceptance test."""
from pathlib import Path
import json,hashlib,sys,numpy as np
from PIL import Image,ImageDraw
D,P,Prior=map(Path,sys.argv[1:4]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));o=json.load(open(Prior/'receipt.json'));n=json.load(open(D/'normal-proof-grid0030.json'));H=lambda b:hashlib.sha256(b).hexdigest();angles={'A':[134.5,134.5625,134.625],'B':[134.6875,134.75,134.8125],'C':[134.875,134.9375,135.]}[r['group']];assert r['complete']and not r['errors']and len(r['frames'])==15 and len(n['rows'])==8
frames=[]
for i,q in enumerate(r['frames']):
 c=q['capture'];a=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(a[::-1].tobytes())==c['sha']and a.shape==(c['h'],c['w'],4)and not c['software']and not c['webgl2']and c['err']==0 and len(q['visible'])==17
 mode='pose-'+format(q['angle'],'.10g').replace('.','p');eligible=q['angle']in angles and q['mode']==mode;assert q['guard']==eligible
 if eligible:assert len(q['draws'])==4 and all(np.max(np.abs(np.array(q['bones'][b][k])-np.array(v)))<=1e-12 for b,qq in m['rig'][format(q['angle'],'.10g')].items()for k,v in qq.items())
 else:assert not q['draws']
 frames.append(a)
assert np.array_equal(frames[6],frames[14]) and np.array_equal(frames[12],frames[13])
anchor=next(a for a in angles if a in [134.5,134.75,135]);j=angles.index(anchor);old={134.5:[2,5,8,11],134.75:[1,4,7,10],135:[0,3,6,9]}[anchor]
for i,b in zip([j,j+3,j+6,j+9],old):assert r['frames'][i]['capture']['sha']==o['frames'][b]['capture']['sha'] and r['frames'][i]['camera']==o['frames'][b]['camera']
def beige(a):R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[];M=Image.new('RGB',(3*370,2*340),'white');d=ImageDraw.Draw(M)
for y,yaw in enumerate([45,0]):
 rr=[]
 for x,a in enumerate(angles):
  i=6+3*y+x;q=r['frames'][i];assert q['angle']==a and q['yaw']==yaw;im=Image.fromarray(frames[i]).convert('RGB');im.thumbnail((365,313));M.paste(im,(x*370,y*340+22));d.text((x*370+4,y*340+4),f'{yaw} {a}',fill='black');rr.append(dict(angle=a,yaw=yaw,beigeProxy=int(beige(frames[i]).sum()),captureSHA=q['capture']['sha']))
 rows.append(rr)
M.save(D/'grid-close-montage0030.jpg',quality=94)
(D/'grid-actual-proof0030.json').write_text(json.dumps(dict(scope=__doc__,group=r['group'],rawFrames=15,normalRows=8,exactAnchor=True,exactFallbackReturn=True,rows=rows,releaseReady=False),indent=2));print(rows)
