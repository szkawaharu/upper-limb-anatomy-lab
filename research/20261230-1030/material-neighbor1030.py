"""Independent all 15 other stock-muscle comparisons for changed 87-degree
native lat/serratus triangles, using exact stock CPU binding source identities.
New identities vs prior pose and source are separately recorded."""
import numpy as np,json,hashlib,sys
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');D=Path('../../work1030/results');BAS=Path('../../work0800/results');O=Path('../results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();EPS=1e-7
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'));s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('# Independent tiny brute-force')],'source SAT helper','exec'))
P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32');F=read('faces').astype(int).reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load(O/'serratus-native-repaired-870700.npz');Y=q['restF32'];G=q['faces'].astype(int);B=q['positionsF32'];nlat=len(L);orig=np.r_[L,B];qpath=D/sys.argv[1];q=np.load(qpath);z=orig.copy();z[q['index']]=q['position'];ff=np.r_[F,G+nlat];xx=np.r_[X,Y];base=orig.copy();p0=np.load(Path('../../work0900/results/material-pixel-guard-7-4-0900.npz'));base[p0['index']]=p0['position'];cf=np.flatnonzero((base[ff]!=z[ff]).any((1,2)))
S0=Path('/tmp/stock-native0700');rr=json.load(open(S0/'receipt.json'));assert rr['allPassed'] and len(rr['source'])==17;pose=next(x for x in rr['poses']if x['angle']==87)
def get(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
def contacts(v,fa,w,fb):
 a=v[fa].astype(float)/S;b=w[fb].astype(float)/S;h=set();u=set();count=0
 for ii,jj in broad(a,b):
  count+=len(ii)
  for st in range(0,len(ii),3000):
   i=ii[st:st+3000];j=jj[st:st+3000];ok=sat(a[i],b[j])<=EPS
   for x,y in zip(i[ok],j[ok]):
    ty,_=classify(v[fa[x]],w[fb[y]]);pair=(int(cf[x]),int(y))
    if ty=='degenerate':u.add(pair)
    elif ty!='separated':h.add(pair)
 return h,u,count
res={'scope':__doc__,'candidateSHA':H(qpath.read_bytes()),'changedFaces':len(cf),'rows':[],'releaseReady':False}
for r in rr['source']:
 k=r['id']
 if k in ('v59Lat','v58Serratus'):continue
 w=get(S0,pose['files'][k],'<f4');t=get(S0/'reference',r['files']['rest'],'<f4');g=get(S0/'reference',r['files']['faces'],'<u4')
 a,u0,n0=contacts(base,ff[cf],w,g);zstock=np.load(qpath);wc=zstock[k] if k in zstock.files else w;b,u1,n1=contacts(z,ff[cf],wc,g);added=b-a;removed=a-b;sourceSeparated=[]
 for i,j in added:
  ty,_=classify(xx[ff[i]],t[g[j]])
  if ty=='separated':sourceSeparated.append((i,j))
 row={'muscle':k,'poseSHA':pose['files'][k]['sha'],'before':len(a),'after':len(b),'added':len(added),'removed':len(removed),'uncertainBefore':len(u0),'uncertainAfter':len(u1),'addedSourceSeparated':len(sourceSeparated),'addedPairs':sorted(added),'removedPairs':sorted(removed),'broadBefore':n0,'broadAfter':n1};res['rows'].append(row);print({k:v for k,v in row.items() if not k.endswith('Pairs')},flush=True);(D/(qpath.stem+'-stock-neighbors0730.json')).write_text(json.dumps(res,indent=2))
