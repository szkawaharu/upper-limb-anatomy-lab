"""Independent exact triangle contacts on original F32 atlas surfaces at
candidate coupled SC–AC–GH joint poses. Sampled, not continuous; no release."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,subprocess,itertools
from scipy.spatial.transform import Rotation as R
from collections import Counter
D=Path('work0330');O=Path('work0730/results');P=Path('work0700/results/shoulder-rig-bones');B=O/'articular-translation-bones';B.mkdir(exist_ok=True);H=lambda b:hashlib.sha256(b).hexdigest()
code=(D/'repo/research/pec_three_exact_contact1230.py').read_text();ns={'Q':Q};exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);classifyQ=ns['classifyQ']
def xq(v):return [tuple(Q.from_float(float(t))for t in x)for x in v]
parts={}
for k in ['scapula','clavicle','humerus']:
 X=np.fromfile(P/f'{k}-rest.f32','<f4').reshape(-1,3).astype(float);F=P/f'{k}-faces.u32';f=np.fromfile(F,'<u4').reshape(-1,3);parts[k]={'X':X,'F':F,'f':f,'Xq':xq(X)}
data=json.loads((O/'ac-articular-translation0730.json').read_text())['rows'];allr=[]
for row in data:
 p,a=row['plane'],row['angle']
 
 variants=[{'mode':'articular-translation','bones':row['bones']}]
 for v in variants:

  tag=f'p{p}-a{a}-{v["mode"]}';files={};qs={}
  for k,q in v['bones'].items():
   b=parts[k];Y=(R.from_quat(q['q']).apply(b['X']-np.array(q['rest']))+np.array(q['p'])).astype('<f4')
   V=B/f'{tag}-{k}.f32';Y.tofile(V);files[k]=V;qs[k]=xq(Y)
  rs=[]
  for k,l in itertools.combinations(parts,2):
   if (k,l)!=('scapula','clavicle') and not (p in [0,40,90] and a in [0,30,60,90,120,135,170,180]):continue
   b,c=parts[k],parts[l];out=B/f'{tag}-{k}-{l}.u32'
   broad=json.loads(subprocess.check_output([str(D/'strict-broad0330'),str(files[k]),str(b['F']),str(files[l]),str(c['F']),str(out)],text=True))
   pairs=np.fromfile(out,'<u4').reshape(-1,2);hits=[];counts=Counter()
   for i,j in pairs:
    i,j=int(i),int(j);f,g=b['f'][i],c['f'][j]
    act,_=classifyQ([qs[k][v]for v in f],[qs[l][v]for v in g]);counts['act-'+act]+=1
    if act=='separated':continue
    rest,_=classifyQ([b['Xq'][v]for v in f],[c['Xq'][v]for v in g]);counts['rest-'+rest]+=1;hits.append([i,j,rest,act])
   rs.append({'pair':[k,l],'actualHits':hits,'sourceSeparated':sum(x[2]=='separated'for x in hits),'counts':dict(counts),'posedSHA':[H(files[k].read_bytes()),H(files[l].read_bytes())]})
  for f in files.values():f.unlink()
  allr.append({'angle':a,'plane':p,'mode':v['mode'],'rows':rs});print(p,a,v['mode'],[(r['pair'],len(r['actualHits']),r['sourceSeparated'])for r in rs],flush=True)
  (O/'ac-articular-translation-exact0730.json').write_text(json.dumps(allr,separators=(',',':')))
