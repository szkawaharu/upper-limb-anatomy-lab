"""Independent exact Float32 affected-face comparisons, nonadjacent plus
integer shared-feature tests for all native lat sheets and native serratus.
Compare identities, not aggregate counts. No full-body qualification."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');D=Path('../../work1030/results');BAS=Path('../../work0800/results');O=Path('../results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();EPS=1e-7
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'));s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('# Independent tiny brute-force')],'source SAT helper','exec'))
p=Path('/tmp/native-lat-field0200');m=json.load(open(p/'manifest.json'))
def read(k):
 f=m['files'][k];b=(p/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32');F=read('faces').astype(int).reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load(O/'serratus-native-repaired-870700.npz');Y=q['restF32'];G=q['faces'].astype(int);B=q['positionsF32'];nlat=len(L);orig=np.r_[L,B];p=D/sys.argv[1];q=np.load(p);z=orig.copy();z[q['index']]=q['position'];assert int(q['latCount'])==nlat;prior=np.load(Path('../../work0900/results/material-pixel-guard-7-4-0900.npz'));orig[prior['index']]=prior['position']
ff=np.r_[F,G+nlat];label=np.r_[labels,np.full(len(B),10)];parts={str(k):ff[(label[ff]==k).all(1)]for k in (0,7,8,9,10)}
sp=importlib.util.spec_from_file_location('shared_exact',Path('../../work0730/results/exact-shared-feature1830.py'));shared=importlib.util.module_from_spec(sp);sp.loader.exec_module(shared)
def pair_inventory(a,b,ia,ib,v,self_):
 if not len(ia) or not len(ib):return set(),set(),0
 A=v[a].astype(float)/S;B=v[b].astype(float)/S;hit=set();unc=set();cnt=0
 for ii,jj in broad(A[ia],B[ib]):
  i=ia[ii];j=ib[jj]
  if self_:
   mask=(i!=j)&~(a[i,:,None]==b[j,None,:]).any((1,2));i=i[mask];j=j[mask]
  cnt+=len(i)
  for st in range(0,len(i),3000):
   ii=i[st:st+3000];jj=j[st:st+3000];ok=sat(A[ii],B[jj])<=EPS
   for u,w in zip(ii[ok],jj[ok]):
    ty,_=classify(v[a[u]],v[b[w]]);pair=(int(u),int(w)) if not self_ else tuple(sorted((int(u),int(w))))
    if ty=='degenerate':unc.add(pair)
    elif ty!='separated':hit.add(pair)
 return hit,unc,cnt
def compare(a,b,self_):
 ma=(orig[a]!=z[a]).any((1,2));mb=(orig[b]!=z[b]).any((1,2));ia=np.flatnonzero(ma);ib=np.flatnonzero(mb);unch=np.flatnonzero(~ma);allb=np.arange(len(b))
 def both(v):
  h,u,n=pair_inventory(a,b,ia,allb,v,self_) if len(ia) else (set(),set(),0)
  h1,u1,n1=pair_inventory(a,b,unch,ib,v,self_) if len(ib) else (set(),set(),0)
  return h|h1,u|u1,n+n1
 a0,u0,n0=both(orig);a1,u1,n1=both(z)
 return {'affectedFirst':len(ia),'affectedSecond':len(ib),'before':len(a0),'after':len(a1),'removed':len(a0-a1),'added':len(a1-a0),'uncertainBefore':len(u0),'uncertainAfter':len(u1),'addedPairs':sorted(a1-a0),'removedPairs':sorted(a0-a1),'broadBefore':n0,'broadAfter':n1}
res={'scope':__doc__,'candidate':p.name,'candidateSHA':H(p.read_bytes()),'rows':[],'releaseReady':False}
for k,f in parts.items():
 active=(orig[f]!=z[f]).any((1,2))
 if not active.any():continue
 ids=np.flatnonzero(active);r=compare(f,f,True);spairs=shared.pair_list(f,active);old=shared.audit(orig,f,spairs);new=shared.audit(z,f,spairs);a={tuple(x['pair']) for x in old['witnesses']};b={tuple(x['pair']) for x in new['witnesses']}
 row={'part':k,'nonadjacent':r,'shared':{'pairs':len(spairs),'before':len(a),'after':len(b),'added':len(b-a),'removed':len(a-b),'addedPairs':sorted(b-a),'removedPairs':sorted(a-b)}};res['rows'].append(row);print('SELF',k,{u:v for u,v in r.items() if not u.endswith('Pairs')},{u:v for u,v in row['shared'].items()if not u.endswith('Pairs')},flush=True)
 (D/(p.stem+'-self-sheet0730.json')).write_text(json.dumps(res,indent=2))
# Exact between native lat sheets. Pair with serratus already independently audited.
keys=['0','7','8','9']
for i,k in enumerate(keys):
 for l in keys[i+1:]:
  a,b=parts[k],parts[l]
  if not ((orig[a]!=z[a]).any()or(orig[b]!=z[b]).any()):continue
  r=compare(a,b,False);res['rows'].append({'pair':[k,l],**r});print('PAIR',k,l,{u:v for u,v in r.items()if not u.endswith('Pairs')},flush=True);(D/(p.stem+'-self-sheet0730.json')).write_text(json.dumps(res,indent=2))
