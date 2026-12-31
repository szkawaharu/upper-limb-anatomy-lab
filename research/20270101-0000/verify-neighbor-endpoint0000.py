"""Exact raw frames and rig/guard checks for discrete near endpoints.
134.75 is intentionally stock and only supplies a measured rig sample.
No continuous path, physical device, or release acceptance."""
from pathlib import Path
import json,hashlib,sys,numpy as np
from PIL import Image,ImageDraw
D,P=map(Path,sys.argv[1:3]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));n=json.load(open(D/'normal-proof-neighbor0000.json'));H=lambda b:hashlib.sha256(b).hexdigest();assert r['complete']and not r['errors'] and len(r['frames'])==15 and len(n['rows'])==6
frames=[]
for i,q in enumerate(r['frames']):
 c=q['capture'];A=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(A[::-1].tobytes())==c['sha'] and A.shape==(c['h'],c['w'],4) and not c['software']and not c['webgl2']and c['err']==0 and len(q['visible'])==17
 eligible=(q['angle']==135 and q['mode']=='candidate')or(q['angle']==134.5 and q['mode']=='neighbor');assert q['guard']==eligible
 if eligible:
  assert len(q['draws'])==4 and all(np.max(np.abs(np.array(q['bones'][b][k])-np.array(v)))<=1e-12 for b,o in m['rig'][str(q['angle'])].items()for k,v in o.items())
 else:assert not q['draws']
 frames.append(A)
assert np.array_equal(frames[4],frames[9]) and np.array_equal(frames[6],frames[7]) and np.array_equal(frames[6],frames[8])
assert r['frames'][6]['bones']==r['frames'][14]['bones'] and r['frames'][6]['fullPose']['elev']==134.75
def beige(a):R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[];M=Image.new('RGB',(3*370,2*340),'white');dr=ImageDraw.Draw(M)
for j,(yaw,ii) in enumerate([(45,[4,5,6]),(0,[12,13,14])]):
 ff=[r['frames'][i]for i in ii];assert all(x['camera']==ff[0]['camera'] for x in ff);row=dict(yaw=yaw,views=[])
 for k,i in enumerate(ii):
  q=r['frames'][i];a=frames[i];row['views'].append(dict(angle=q['angle'],mode=q['mode'],beigeProxy=int(beige(a).sum()),captureSHA=q['capture']['sha']))
  p=Image.fromarray(a).convert('RGB');p.thumbnail((365,313));M.paste(p,(k*370,j*340+22));dr.text((k*370+4,j*340+4),f'{yaw} {q["angle"]} {q["mode"]}',fill='black')
 rows.append(row);print(row)
M.save(D/'neighbor-close-montage0000.jpg',quality=94)
(D/'neighbor-endpoint-proof0000.json').write_text(json.dumps(dict(scope=__doc__,rawFrames=15,normalRows=6,exactFallbackReturn=True,rows=rows,measured134p75=dict(pose=r['frames'][6]['fullPose'],bones=r['frames'][6]['bones'],captureSHA=r['frames'][6]['capture']['sha']),releaseReady=False),indent=2))
