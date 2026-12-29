"""Source-relative lower latissimus vs original moving serratus static
86 and 87 endpoints, exact rational intersection classifier after
conservative numerical AABB/SAT broadphase. Diagnostic only."""
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import numpy as np,json,hashlib,vtk
R=Path('research');H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);EPS=1e-7;S=.00555
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'))
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('cfg=json.loads')],'source SAT helper','exec'))
D=Path('../results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'));f=m['files']['sourceFloat32'];raw=(P/f['file']).read_bytes();assert H(raw)==f['sha256'];X=np.frombuffer(raw,'<f4').reshape(-1,3);F=np.fromfile('/tmp/native-lat-lower0630/faces.u32','<u4').reshape(-1,3);rec=json.load(open(D/'lat-lower-native0630.json'));assert H(F.tobytes())==rec['faceSHA']
S0=Path('/tmp/stock-native0630');r=json.load(open(S0/'receipt.json'));assert r['allPassed'];src=next(x for x in r['source']if x['id']=='v58Serratus');f=src['files']['faces'];b=(S0/'reference'/f['name']).read_bytes();assert H(b)==f['sha'];G=np.frombuffer(b,'<u4').reshape(-1,3);f=src['files']['rest'];b=(S0/'reference'/f['name']).read_bytes();assert H(b)==f['sha'];Y=np.frombuffer(b,'<f4').reshape(-1,3)
def audit(v,w):
 a=v[F].astype(float)/S;b=w[G].astype(float)/S;hit=set();unc=set();count=0;ex=0
 for i,j in broad(a,b):
  count+=len(i)
  for st in range(0,len(i),3000):
   ii=i[st:st+3000];jj=j[st:st+3000];sel=sat(a[ii],b[jj])<=EPS
   for x,y in zip(ii[sel],jj[sel]):
    x=int(x);y=int(y);kind,_=classify(v[F[x]],w[G[y]]);ex+=1
    if kind=='degenerate':unc.add((x,y))
    elif kind!='separated':hit.add((x,y))
 return hit,unc,count,ex
base,un,c,e=audit(X,Y);print('rest',len(base),len(un),c,e,flush=True)
result={'scope':__doc__,'restIntersections':len(base),'restUnresolved':len(un),'rows':[],'releaseReady':False}
for ang in [86,87]:
 f=next(x for x in rec['rows']if x['angle']==ang);b=(Path('/tmp/native-lat-lower0630')/f['file']).read_bytes();assert H(b)==f['sha'];v=np.frombuffer(b,'<f4').reshape(-1,3);f=next(x for x in r['poses']if x['angle']==ang)['files']['v58Serratus'];b=(S0/f['name']).read_bytes();assert H(b)==f['sha'];w=np.frombuffer(b,'<f4').reshape(-1,3)
 h,u,c,e=audit(v,w);new=h-base;confirmed=[];unknown=[]
 for x,y in new:
  kind,_=classify(X[F[x]],Y[G[y]])
  if kind=='separated':confirmed.append((x,y))
  else:unknown.append((x,y,kind))
 row={'angle':ang,'candidateIntersections':len(h),'candidateUnresolved':len(u),'newConfirmed':len(confirmed),'remainingNewUncertain':len(unknown),'newPairs':sorted(confirmed),'newUncertainPairs':unknown,'broadCandidates':c,'exactTests':e};result['rows'].append(row);print({k:v for k,v in row.items()if 'Pairs'not in k},flush=True);(D/'lat-serratus-endpoints0630.json').write_text(json.dumps(result,indent=2))
print('complete',flush=True)
