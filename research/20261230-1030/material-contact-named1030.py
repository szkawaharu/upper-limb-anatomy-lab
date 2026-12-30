"""Exact source-relative inter-muscle pair audit for simultaneous native
lat and native serratus at 87; unqualified candidate until all tests pass."""
import numpy as np,json,hashlib,sys
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');D=Path('../../work1030/results');BAS=Path('../../work0800/results');OLD=Path('../results');H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);EPS=1e-7;S=.00555
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'));s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('cfg=json.loads')],'source SAT helper','exec'))
P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').reshape(-1,3);F=read('faces').reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load(OLD/'serratus-native-repaired-870700.npz');Y=q['restF32'];G=q['faces'];B=q['positionsF32'];Z=np.concatenate([L,B])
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
base,uu,cc=audit(X,Y);prior=np.load(Path('../../work0900/results/material-pixel-guard-7-4-0900.npz'));R0=Z.copy();R0[prior['index']]=prior['position'];h0,u0,c0=audit(R0[:len(L)],R0[len(L):]);new0=h0-base
print('base native rest',len(base),'new',len(new0),'uncertain',len(u0),flush=True)
res={'scope':__doc__,'nativeRestContacts':len(base),'baselineNew':len(new0),'baselineUncertain':len(u0),'rows':[],'releaseReady':False}
for fn in sys.argv[1:]:
 p=D/fn;z=np.load(p);v=Z.copy();v[z['index']]=z['position'];assert int(z['latCount'])==len(L);h,u,cnt=audit(v[:len(L)],v[len(L):]);new=h-base;confirmed=[];unc=[]
 for a,b in new:
  typ,_=classify(X[F[a]],Y[G[b]])
  if typ=='separated':confirmed.append((a,b))
  else:unc.append((a,b,typ))
 conf=set(confirmed);row={'file':fn,'candidateSHA':H(p.read_bytes()),'newConfirmed':len(conf),'retainedPrior':len(conf&new0),'removedPrior':len(new0-conf),'additionalNew':len(conf-new0),'restUncertain':len(unc),'candidateUncertain':len(u),'broadCandidates':cnt,'newPairs':sorted(conf),'addedPairs':sorted(conf-new0),'uncertainPairs':unc};res['rows'].append(row);print({k:v for k,v in row.items()if 'Pairs'not in k},flush=True);(D/(p.stem+'-contact0900.json')).write_text(json.dumps(res,indent=2))
