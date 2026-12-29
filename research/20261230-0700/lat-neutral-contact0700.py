"""Exact rest-relative contact count comparison on selected harmonic
nearest-side diagnostic trials. Evaluate affected plus all original
witness triangles; all candidates shape-unqualified until repaired."""
import numpy as np,json,gzip,hashlib,sys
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
X=read('sourceFloat32').reshape(-1,3);F=read('faces').reshape(-1,3);S0=Path('/tmp/stock-native0700');r=json.load(open(S0/'receipt.json'));src=next(x for x in r['source']if x['id']=='v58Serratus')
def sr(k,dtype):
 f=src['files'][k];b=(S0/'reference'/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
Y=sr('rest','<f4');G=sr('faces','<u4');a=next(x for x in r['poses']if x['angle']==87)['files']['v58Serratus'];v=(S0/a['name']).read_bytes();assert H(v)==a['sha'];B=np.frombuffer(v,'<f4').reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3)
base=json.load(gzip.open(R/'20261230-0630/lat-serratus-endpoints0630.json.gz'));base=set(map(tuple,next(x for x in base['rows']if x['angle']==87)['newPairs']));assert len(base)==4532
def audit(v,cf):
 a=v[F[cf]].astype(float)/S;b=B[G].astype(float)/S;hit=set();unc=set();cnt=0
 for ii,jj in broad(a,b):
  cnt+=len(ii)
  for st in range(0,len(ii),3000):
   i=ii[st:st+3000];j=jj[st:st+3000];sel=sat(a[i],b[j])<=EPS
   for x,y in zip(cf[i[sel]],j[sel]):
    x=int(x);y=int(y);typ,_=classify(v[F[x]],B[G[y]])
    if typ=='degenerate':unc.add((x,y))
    elif typ!='separated':hit.add((x,y))
 return hit,unc,cnt
files=sys.argv[1:]or [f'lat-nearest-r14-l{lam:g}-s{scale:g}0700.npz'for lam,scale in [(4,.25),(4,.5),(4,1),(1,.5),(1,1),(.2,.5),(.2,1)]]
res={'scope':__doc__,'baselineNew':len(base),'rows':[],'releaseReady':False}
for fn in files:
 p=D/fn;z=np.load(p);V=L.copy();V[z['index']]=z['position'];cf=np.flatnonzero(np.isin(F,z['index']).any(1));cs=set(cf.tolist());baseAffected={xy for xy in base if xy[0] in cs};h,u,cnt=audit(V,cf);new=h-base;newTrue=[];restContacts=[];restUnc=[]
 for a,b in new:
  typ,_=classify(X[F[a]],Y[G[b]])
  if typ=='separated':newTrue.append((a,b))
  elif typ=='degenerate':restUnc.append((a,b))
  else:restContacts.append((a,b))
 remaining=(base-baseAffected)|(h&base);total=len(remaining)+len(newTrue);row={'file':fn,'candidateSHA':H(p.read_bytes()),'changedFaces':len(cf),'remainingPriorNew':len(remaining),'removedPriorNew':len(base)-len(remaining),'additionalNewConfirmed':len(newTrue),'restContacts':len(restContacts),'candidateUnresolved':len(u),'restUnresolved':len(restUnc),'newTotal':total,'newPairs':sorted(newTrue),'remainingPriorPairs':sorted(remaining),'uncertainPairs':sorted(u),'broadCandidates':cnt};res['rows'].append(row);print({k:v for k,v in row.items()if 'Pairs'not in k},flush=True);(D/'lat-neutral-contact0700.json').write_text(json.dumps(res,indent=2))
