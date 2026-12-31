"""Verify sample-rig invariance and exact AABB separation of both
static split trapezius meshes from moving humerus at all nine poses.
Other assessed bone transforms invariant under this measured script;
not a continuous-motion certificate or physical device claim."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
G=Path('../grid0130');D=Path('../grid1400');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open('/tmp/stock-grid0030/receipt.json'));poses=r['poses'];angles=[p['angle']for p in poses];assert angles==[134.5+i/16 for i in range(9)]
base=poses[-1]['meta']['bones']
stable={k:all(p['meta']['bones'][k]==base[k] for p in poses)for k in ['scapula','clavicle','humerus']};assert stable['scapula']and stable['clavicle']
# All source geometry identities match atlas receipt.
idx={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};b=Path('/tmp/atlas0530/FMA23130.stl').read_bytes();assert H(b)==idx['FMA23130']['sha256'];dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('a','<u2')]);A=np.frombuffer(b,dtype=dt,offset=84)['v'].astype(float).reshape(-1,3);V=np.c_[-(A[:,0]+14),1.7/S+A[:,2]-1341,A[:,1]+72+.08/S];lo,hi=V.min(0),V.max(0)
rows=[]
for tag,prefix in [('upper-contact-h3-bidirectional-b0130','trap'),('middle-shoulder-gap-b0130-hybrid','middle')]:
 p=D/(tag+'-part');q=json.load(open(p/'receipt.json'))
 def read(fn,t,h):b=(p/fn).read_bytes();assert H(b)==q[h];return np.frombuffer(b,t).reshape(-1,3)
 Y=read(prefix+'-decoded.bin','<f8','decodedSHA')/S;F=read(prefix+'-faces.bin','<u4','facesSHA')
 # Compare exact decoded triangles in rest humerus coordinates, pad by
 # .1mm and rounding allowance; if no AABB overlap, no triangle contact.
 for x in poses:
  rr=x['meta']['bones']['humerus'];Q=Rotation.from_quat(rr['q']).inv().apply(Y-np.array(rr['p'])/S)+np.array(rr['rest'])/S
  T0=Q[F].min(1);T1=Q[F].max(1);over=(T0<=hi+.100001).all(1)&(T1>=lo-.100001).all(1)
  # Per-face conservative axis gap, minimum across faces.
  gap=np.maximum(np.maximum(lo-T1,T0-hi),0).max(1)
  rows.append(dict(tag=tag,angle=x['angle'],aabbCandidateFaces=int(over.sum()),minimumAxisSeparationMm=float(gap.min(initial=1e10))))
out=dict(scope=__doc__,stableRig=stable,rows=rows,allHumerusDisjoint=all(x['aabbCandidateFaces']==0 for x in rows),releaseReady=False);(G/'nine-B-shoulder-bones0130.json').write_text(json.dumps(out,indent=2));print(out)
