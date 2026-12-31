"""Exact raw actual three-pose rendering and nine measured stock rigs.
No continuous morph or physical device proof."""
from pathlib import Path
import sys,json,hashlib,numpy as np
from PIL import Image,ImageDraw
from scipy.spatial.transform import Rotation,Slerp
D,P,Prior=map(Path,sys.argv[1:4]);r=json.load(open(D/'receipt.json'));m=json.load(open(P/'manifest.json'));o=json.load(open(Prior/'receipt.json'));n=json.load(open(D/'normal-proof-midpoint0030.json'));H=lambda b:hashlib.sha256(b).hexdigest();assert r['complete']and not r['errors']and len(r['frames'])==15 and len(n['rows'])==8
frames=[]
for i,q in enumerate(r['frames']):
 c=q['capture'];A=np.array(Image.open(D/f'trap-compare-{i}.png').convert('RGBA'));assert H(A[::-1].tobytes())==c['sha']and A.shape==(c['h'],c['w'],4)and not c['software']and not c['webgl2']and c['err']==0 and len(q['visible'])==17
 eligible=(q['angle']==135 and q['mode']=='candidate')or(q['angle']==134.5 and q['mode']=='neighbor')or(q['angle']==134.75 and q['mode']=='middle');assert q['guard']==eligible
 if eligible:assert len(q['draws'])==4 and all(np.max(np.abs(np.array(q['bones'][b][k])-np.array(v)))<=1e-12 for b,o0 in m['rig'][str(q['angle'])].items()for k,v in o0.items())
 else:assert not q['draws']
 frames.append(A)
assert np.array_equal(frames[6],frames[14])and np.array_equal(frames[12],frames[13])
for a,b in [(0,0),(2,1),(3,2),(5,3),(6,4),(8,5),(9,12),(11,13)]:
 assert r['frames'][a]['capture']['sha']==o['frames'][b]['capture']['sha'] and r['frames'][a]['camera']==o['frames'][b]['camera'] and r['frames'][a]['bones']==o['frames'][b]['bones']
def beige(a):R,G,B=np.moveaxis(a[:,:,:3].astype(float),-1,0);return(R>=G)&(G>=B)&(G>70)&(G>R*.70)&(B>G*.60)
rows=[];M=Image.new('RGB',(4*370,2*340),'white');dr=ImageDraw.Draw(M)
for j,(yaw,ii,stock) in enumerate([(45,[6,7,8],6),(0,[9,10,11],14)]):
 ff=[r['frames'][i]for i in ii];prior=o['frames'][stock];assert all(q['camera']==ff[0]['camera']for q in ff) and prior['camera']==ff[0]['camera'];A=np.array(Image.open(Prior/f'trap-compare-{stock}.png').convert('RGBA'));assert H(A[::-1].tobytes())==prior['capture']['sha']
 row=dict(yaw=yaw,views=[])
 for k,(q,p) in enumerate(zip(ff+[prior],[frames[i]for i in ii]+[A])):
  row['views'].append(dict(angle=q['angle'],mode=q['mode'],beigeProxy=int(beige(p).sum()),captureSHA=q['capture']['sha']));im=Image.fromarray(p).convert('RGB');im.thumbnail((365,313));M.paste(im,(k*370,j*340+22));dr.text((k*370+4,j*340+4),f'{yaw} {q["angle"]} {q["mode"]}',fill='black')
 rows.append(row);print(row)
M.save(D/'midpoint-close-montage0030.jpg',quality=94)
s=r['rigSamples'];assert len(s)==9 and [q['pose']['elev']for q in s]==[134.5+i/16 for i in range(9)]and all(q['pose']['plane']==90 and len(q['visible'])==17 for q in s)
for i,a in [(0,134.5),(4,134.75),(8,135)]:assert s[i]['bones']==next(f['bones']for f in r['frames']if f['angle']==a and f['guard'])
errs=[]
for k in s[0]['bones']:
 S=Slerp([0,1],Rotation.from_quat([s[0]['bones'][k]['q'],s[-1]['bones'][k]['q']]))
 for i,q in enumerate(s):
  exp=S(i/8);act=Rotation.from_quat(q['bones'][k]['q']);dp=np.asarray(q['bones'][k]['p'])-((1-i/8)*np.asarray(s[0]['bones'][k]['p'])+i/8*np.asarray(s[-1]['bones'][k]['p']))
  errs.append(dict(bone=k,angle=q['pose']['elev'],slerpAngularErrorDeg=float(np.rad2deg((exp.inv()*act).magnitude())),pivotError=float(np.linalg.norm(dp))))
out=dict(scope=__doc__,rawFrames=15,normalRows=8,exactPriorEndpointFrames=True,exactFallbackReturn=True,rows=rows,measuredRigCount=9,slerpSampleErrors=errs,releaseReady=False);(D/'midpoint-actual-proof0030.json').write_text(json.dumps(out,indent=2));(D/'measured-rig-grid0030.json').write_text(json.dumps(dict(scope='Actual ordinary WebKit measured discrete stock rigs, no corrected path claim',samples=s,releaseReady=False),indent=2));print('max sampled angle/pivot errors',max(x['slerpAngularErrorDeg']for x in errs),max(x['pivotError']for x in errs))
