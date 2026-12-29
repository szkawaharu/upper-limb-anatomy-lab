"""Exact static source-relative native lat vs native serratus candidates
at 86/87. Native serratus has different source topology from stock;
triangle counts are within its own reference, not directly equivalent."""
import numpy as np,json,hashlib,sys
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');D=Path('../results');H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);EPS=1e-7;S=.00555
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'))
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('cfg=json.loads')],'source SAT helper','exec'))
P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').reshape(-1,3);F=read('faces').reshape(-1,3);l=np.load(R/'20261229-1730/serratus-exact-restore-native1730.npz');Y=l['restF32'];G=l['faces'].reshape(-1,3)
def audit(v,w):
 a=v[F].astype(float)/S;b=w[G].astype(float)/S;hit=set();unc=set();cnt=0
 for i,j in broad(a,b):
  cnt+=len(i)
  for st in range(0,len(i),3000):
   ii=i[st:st+3000];jj=j[st:st+3000];sel=sat(a[ii],b[jj])<=EPS
   for x,y in zip(ii[sel],jj[sel]):
    x=int(x);y=int(y);typ,_=classify(v[F[x]],w[G[y]])
    if typ=='degenerate':unc.add((x,y))
    elif typ!='separated':hit.add((x,y))
 return hit,unc,cnt
base,uu,cc=audit(X,Y);print('native rest',len(base),len(uu),cc,flush=True)
files=sys.argv[1:]or ['serratus-bone-final-geodesic-870700.npz','serratus-bone-final-harmonic-860700.npz','serratus-contact-geodesic-870700.npz','serratus-contact-geodesic-860700.npz']
res={'scope':__doc__,'nativeRestContacts':len(base),'nativeRestUncertain':len(uu),'rows':[],'releaseReady':False}
for fn in files:
 p=D/fn;z=np.load(p);assert np.array_equal(z['faces'],G)and np.array_equal(z['restF32'],Y);ang=86 if '-86' in fn else 87;v=np.fromfile(f'/tmp/native-lat-lower0630/{ang}.f32','<f4').reshape(-1,3);w=z['positionsF32'];h,u,cnt=audit(v,w);new=h-base;yes=[];un=[]
 for a,b in new:
  typ,_=classify(X[F[a]],Y[G[b]])
  if typ=='separated':yes.append((a,b))
  else:un.append((a,b,typ))
 row={'file':fn,'angle':ang,'candidateSHA':H(p.read_bytes()),'contacts':len(h),'newConfirmed':len(yes),'uncertainRest':len(un),'uncertainCandidate':len(u),'broadCandidates':cnt,'newPairs':sorted(yes),'uncertainPairs':un};res['rows'].append(row);print({k:v for k,v in row.items()if 'Pairs'not in k},flush=True);(D/'lat-native-serr-contact0700.json').write_text(json.dumps(res,indent=2))
