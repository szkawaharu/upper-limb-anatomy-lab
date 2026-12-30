"""Independent exact triangulated source contact for selected linked
articular/manual-coupling candidate poses, 79 stationary source components
and three moving bones. Not continuous or clinical validation."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,subprocess,itertools,re,sys
from scipy.spatial.transform import Rotation as R
D=Path('work0330');O=Path('work0800/results');P=Path('work0700/results/shoulder-rig-bones');B=O/'gh-torso';H=lambda b:hashlib.sha256(b).hexdigest()
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);cl=ns['classifyQ']
def xq(v):return [tuple(Q.from_float(float(t))for t in x)for x in v]
man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',(D/'repo/index.html').read_text()).group(1));parts={}
for r in man:
 k=r['id'];X=np.fromfile(B/f'{k}.f32','<f4').reshape(-1,3);F=B/f'{k}.u32';f=np.fromfile(F,'<u4').reshape(-1,3);parts[k]={'X':X,'f':f,'F':F,'V':B/f'{k}.f32','lo':X.min(0),'hi':X.max(0)}
assert len(parts)==79
moves={}
for k in ['scapula','clavicle','humerus']:
 X=np.fromfile(P/f'{k}-rest.f32','<f4').reshape(-1,3);F=P/f'{k}-faces.u32';f=np.fromfile(F,'<u4').reshape(-1,3);moves[k]={'X':X,'F':F,'f':f}
rows=[]
for fn in ['sc-translation-target0800.json','manual-coupling0800.json']:
 for q in json.load(open(O/fn)):
  if q['marginPass']:rows.append((fn,q))
out=[]
for fn,r in rows:
 for mode,b in [('candidate',r['bones'])]+([('beforeSCtranslation',r['baseBones'])]if fn.startswith('sc-')else []):
  posed={};hits=[]
  for k,q in b.items():
   X=moves[k]['X'];Y=(R.from_quat(q['q']).apply(X.astype(float)-q['rest'])+q['p']).astype('<f4');V=O/f'select-{k}.f32';Y.tofile(V);posed[k]={**moves[k],'Y':Y,'V':V,'lo':Y.min(0),'hi':Y.max(0)}
  pairList=[(k,l,posed[k],posed[l])for k,l in itertools.combinations(posed,2)]
  pairList += [(k,l,posed[k],{**c,'Y':c['X']})for k in posed for l,c in parts.items()]
  for k,l,q,c in pairList:
   if np.any(q['hi']<c['lo'])or np.any(c['hi']<q['lo']):continue
   tmp=O/'selected-tmp.u32';subprocess.check_output([str(D/'strict-broad0330'),str(q['V']),str(q['F']),str(c['V']),str(c['F']),str(tmp)],text=True)
   rr=[]
   for i,j in np.fromfile(tmp,'<u4').reshape(-1,2):
    i,j=int(i),int(j);f,g=q['f'][i],c['f'][j];act,_=cl(xq(q['Y'][f]),xq(c['Y'][g]))
    if act=='separated':continue
    src,_=cl(xq(q['X'][f]),xq(c['X'][g]));rr.append([i,j,src,act])
   if rr:hits.append({'pair':[k,l],'actualHits':rr,'sourceSeparated':sum(x[2]=='separated'for x in rr)})
  row={'candidateType':fn,'plane':r['plane'],'angle':r['angle'],'axial':r.get('axial',0),'mode':mode,'stationaryCount':79,'rows':hits};out.append(row);print(fn,r['plane'],r['angle'],mode,[(q['pair'],len(q['actualHits']),q['sourceSeparated'])for q in hits],flush=True);(O/'selected-exact0800.json').write_text(json.dumps(out,separators=(',',':')))
