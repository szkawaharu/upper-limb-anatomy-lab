"""Compare source-verified 79 stationary trunk atlas components with the
three moving shoulder bones in coupled SC–AC–GH research candidates.
Exact triangle intersections, pose samples only; no clinical claim."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,subprocess,itertools,re,sys
from scipy.spatial.transform import Rotation as R
from collections import Counter
D=Path('work0330');O=Path('work0800/results');P=Path('work0700/results/shoulder-rig-bones');B=O/'gh-rest-torso';B.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);classifyQ=ns['classifyQ']
def xq(v):return [tuple(Q.from_float(float(t))for t in x)for x in v]
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in atlas['verified']};parts={}
for r in man:
 k,fn=r['id'],r['file'];raw=(Path('/tmp/atlas0530')/fn).read_bytes();assert H(raw)==ids[fn[:-4]]['sha256']
 dtype=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(raw,dtype=dtype,offset=84,count=int.from_bytes(raw[80:84],'little'))['v'].astype(float).reshape(-1,3);v,ix=np.unique(v,axis=0,return_inverse=True);f=ix.reshape(-1,3).astype('<u4');X=np.c_[-(v[:,0]+14)*S,1.70+(v[:,2]-1341)*S,(v[:,1]+72)*S+.08].astype('<f4');V=B/f'{k}.f32';F=B/f'{k}.u32';X.tofile(V);f.tofile(F);parts[k]={'X':X,'f':f,'V':V,'F':F,'lo':X.min(0),'hi':X.max(0)}
assert len(parts)==79
moves={}
for k in ['scapula','clavicle','humerus']:
 X=np.fromfile(P/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float);F=P/f'{k}-faces.u32';f=np.fromfile(F,'<u4').reshape(-1,3);moves[k]={'X':X,'F':F,'f':f}
data=json.loads((O/'gh-source-rest-arc0800.json').read_text())['rows'];out=[]
for row in data:
 p,a=row['plane'],row['angle']
 if row['mode']!='sourceRestArcTransport' or row['angle']>row['transitionDeg']:continue
 stock=row['baseBones'];cand=row['bones']
 for v,mode in [(cand,'sourceRestArcTransport')]:
  hits=[]
  for k,q in v.items():
   if k!='humerus':continue
   b=moves[k];Y=(R.from_quat(q['q']).apply(b['X']-np.array(q['rest']))+np.array(q['p'])).astype('<f4');V=B/f'{k}-current.f32';Y.tofile(V);Yq=xq(Y);lo=Y.min(0);hi=Y.max(0)
   for l,c in parts.items():
    if np.any(hi<c['lo'])or np.any(c['hi']<lo):continue
    outF=B/'tmp.u32';br=json.loads(subprocess.check_output([str(D/'strict-broad0330'),str(V),str(b['F']),str(c['V']),str(c['F']),str(outF)],text=True));pairs=np.fromfile(outF,'<u4').reshape(-1,2)
    if not len(pairs):continue
    rows=[]
    for i,j in pairs:
     i,j=int(i),int(j);f,g=b['f'][i],c['f'][j]
     act,_=classifyQ([Yq[v]for v in f],xq(c['X'][g]))
     if act=='separated':continue
     rest,_=classifyQ(xq(b['X'][f]),xq(c['X'][g]));rows.append([i,j,rest,act])
    if rows:hits.append({'pair':[k,l],'actualHits':rows,'sourceSeparated':sum(x[2]=='separated'for x in rows)})
  out.append({'plane':p,'angle':a,'mode':mode,'transitionDeg':row['transitionDeg'],'stationaryCount':len(parts),'rows':hits});print(p,a,mode,[(r['pair'],len(r['actualHits']),r['sourceSeparated'])for r in hits],flush=True)
  (O/'gh-rest-torso-exact0800.json').write_text(json.dumps(out,separators=(',',':')))
