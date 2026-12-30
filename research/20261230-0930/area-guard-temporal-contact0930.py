"""Exact source-relative inter-muscle pair audit for simultaneous native
lat and native serratus at 87; unqualified candidate until all tests pass."""
import numpy as np,json,hashlib,sys
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');D=Path('../../work0930/results');BAS=Path('../../work0800/results');OLD=Path('../results');H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);EPS=1e-7;S=.00555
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

base,uu,cc=audit(X,Y);rows=[]
P=Path('../../work0930/results/temporal-area-knots')
for ang in [86,86.25,86.5,86.75]:
 a=np.fromfile(P/f'base-{ang:g}.f32','<f4').reshape(-1,3);b=np.fromfile(P/f'candidate-{ang:g}.f32','<f4').reshape(-1,3)
 h0,u0,c0=audit(a[:len(L)],a[len(L):]);h1,u1,c1=audit(b[:len(L)],b[len(L):]);n0=h0-base;n1=h1-base;r={'angle':ang,'sourceContacts':len(base),'baseNew':len(n0),'candidateNew':len(n1),'additionalNew':len(n1-n0),'removedPrior':len(n0-n1),'candidateUncertain':len(u1),'baseUncertain':len(u0),'baseSHA':H(a.tobytes()),'candidateSHA':H(b.tobytes()),'addedPairs':sorted(n1-n0)}
 print({k:v for k,v in r.items()if k!='addedPairs'},flush=True);rows.append(r);(D/'guard-temporal-area-contact0930.json').write_text(json.dumps({'scope':'Exact source-relative native lat/serratus triangle pair identities on five static knots; not continuous or whole-body proof.','rows':rows,'releaseReady':False},indent=2))
