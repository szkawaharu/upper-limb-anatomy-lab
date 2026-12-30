"""Exact source triangle contact at sampled original rig poses for a
transported group orientation (fixed shaft and original joint pivots).
No clinical or release acceptance."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,subprocess,sys
from scipy.spatial.transform import Rotation as R
from collections import Counter
D=Path('work0330');O=Path('work0800/results');P=Path('work0700/results/shoulder-rig-bones');mode=sys.argv[1];landmark='AC';B=O/f'gh-combined-exact-{mode}-{landmark}';B.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);classifyQ=ns['classifyQ']
def xq(v):return [tuple(Q.from_float(float(t))for t in x)for x in v]
parts={}
for k in ['scapula','clavicle','humerus']:
 X=np.fromfile(P/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float);F=P/f'{k}-faces.u32';f=np.fromfile(F,'<u4').reshape(-1,3);parts[k]={'X':X,'F':F,'f':f}
data=json.load(open(O/'gh-ac-combined0800.json'))['rows'];out=[]
for row in data:
 if row['mode']!=mode:continue
 p,a=row['plane'],row['angle'];bones=row['bones'];files={};vs={}
 for k,q in bones.items():
  b=parts[k];Y=(R.from_quat(q['q']).apply(b['X']-np.array(q['rest']))+np.array(q['p'])).astype('<f4');V=B/f'{k}.f32';Y.tofile(V);files[k]=V;vs[k]=Y
 rs=[]
 for k,l in [('scapula','clavicle'),('scapula','humerus'),('clavicle','humerus')]:
  b,c=parts[k],parts[l];bf=B/'tmp.u32';broad=json.loads(subprocess.check_output([str(D/'strict-broad0330'),str(files[k]),str(b['F']),str(files[l]),str(c['F']),str(bf)],text=True));pairs=np.fromfile(bf,'<u4').reshape(-1,2);hits=[]
  for i,j in pairs:
   i,j=int(i),int(j);f,g=b['f'][i],c['f'][j];ty,_=classifyQ(xq(vs[k][f]),xq(vs[l][g]))
   if ty=='separated':continue
   st,_=classifyQ(xq(b['X'][f]),xq(c['X'][g]));hits.append([i,j,st,ty])
  rs.append({'pair':[k,l],'actualHits':hits,'sourceSeparated':sum(v[2]=='separated'for v in hits),'posedSHA':[H(files[k].read_bytes()),H(files[l].read_bytes())]})
 out.append({'plane':p,'angle':a,'mode':mode,'landmark':landmark,'oldAcMarkerDisconnectionMm':row['oldAcMarkerDisconnectionMm'],'rows':rs});print(p,a,mode,landmark,round(row['oldAcMarkerDisconnectionMm'],2),[(r['pair'],r['sourceSeparated'])for r in rs],flush=True)
 (O/f'gh-ac-combined-exact-{mode}-{landmark}.json').write_text(json.dumps(out,separators=(',',':')))
