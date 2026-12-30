"""All changed stock lower trapezius faces versus all other same-body
components (including changed native). Exact rational triangle comparisons
at static 87°, original stock source shapes relative to the current guard.
No release/continuous clinical claim."""
import numpy as np,json,hashlib
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');D=Path('../../work1000/results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();EPS=1e-7
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'));s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('# Independent tiny brute-force')],'source SAT helper','exec'))
P0=Path('/tmp/native-lat-field0200');m=json.load(open(P0/'manifest.json'))
def rd(k):
 f=m['files'][k];b=(P0/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load('../results/serratus-native-repaired-870700.npz');B=q['positionsF32'];G=q['faces'];orig=np.r_[L,B];n=len(L)
q=np.load('../../work0900/results/material-pixel-guard-7-4-0900.npz');base=orig.copy();base[q['index']]=q['position'];p=D/'shared-curl-local-four-6-21000.npz';q=np.load(p);z=orig.copy();z[q['index']]=q['position']
S0=Path('/tmp/stock-native0700');r=json.load(open(S0/'receipt.json'));assert r['allPassed'];pose=next(x for x in r['poses']if x['angle']==87)
def read(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
meshes={x['id']:(read(S0,pose['files'][x['id']],'<f4'),read(S0/'reference',x['files']['faces'],'<u4'))for x in r['source']}
new={k:(q[k] if k in q.files else v,f)for k,(v,f) in meshes.items()};meshes['v59Lat']=(base[:n],F);new['v59Lat']=(z[:n],F);meshes['v58Serratus']=(base[n:],G);new['v58Serratus']=(z[n:],G)
tr=np.load('../../work0730/results/trap87-corrected0730.npz');meshes['v59TrapUpper']=new['v59TrapUpper']=(tr['position'],tr['faces'])
def audit(v,f,ids,w,g,self_=False):
 a=v[f[ids]].astype(float)/S;b=w[g].astype(float)/S;hit=set();unc=set()
 for ii,jj in broad(a,b):
  i=ids[ii];j=jj
  if self_:
   sel=(i!=j)&~(f[i,:,None]==g[j,None,:]).any((1,2));i=i[sel];j=j[sel]
  for t in range(0,len(i),2500):
   ii=i[t:t+2500];jj=j[t:t+2500];mask=sat(v[f[ii]].astype(float)/S,w[g[jj]].astype(float)/S)<=EPS
   for x,y in zip(ii[mask],jj[mask]):
    typ,_=classify(v[f[x]],w[g[y]]);key=tuple(sorted((int(x),int(y))))if self_ else (int(x),int(y))
    if typ=='degenerate':unc.add(key)
    elif typ!='separated':hit.add(key)
 return hit,unc
import importlib.util
sp=importlib.util.spec_from_file_location('shared_exact',Path('../../work0730/results/exact-shared-feature1830.py'));shared=importlib.util.module_from_spec(sp);sp.loader.exec_module(shared)
k='v59TrapLower';v,f=meshes[k];vv,_=new[k];cv=np.any(v!=vv,1);cf=np.flatnonzero(cv[f].any(1));rows=[]
for j,(w,g) in meshes.items():
 a,u=audit(v,f,cf,w,g,k==j);b,uu=audit(vv,f,cf,new[j][0],g,k==j);rows.append({'target':j,'prior':len(a),'candidate':len(b),'added':len(b-a),'removed':len(a-b),'uncertainPrior':len(u),'uncertainCandidate':len(uu),'addedPairs':sorted(b-a)})
spairs=shared.pair_list(f,cv[f].any(1));a=shared.audit(v,f,spairs);b=shared.audit(vv,f,spairs);aa={tuple(x['pair'])for x in a['witnesses']};bb={tuple(x['pair'])for x in b['witnesses']}
res={'scope':__doc__,'candidateSHA':H(p.read_bytes()),'changedVertices':int(cv.sum()),'changedFaces':len(cf),'maxMoveMm':float(N(vv.astype(float)-v.astype(float)).max()/S),'rows':rows,'shared':{'prior':len(aa),'candidate':len(bb),'added':len(bb-aa),'removed':len(aa-bb),'pairs':len(spairs)},'releaseReady':False};(D/'audit-local-extra-stock1000.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,indent=2))
