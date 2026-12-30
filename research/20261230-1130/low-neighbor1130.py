"""All 16 other stock muscles vs native lat at exact low model-control angle;
same face identity against original native/stock source rest. Static, not
clinical or continuous verification."""
import numpy as np,json,hashlib,sys
from pathlib import Path
from fractions import Fraction as Q
from scipy.spatial import cKDTree
import vtk
R=Path('research');D=Path('../../work1130/results');BAS=Path('../../work0800/results');O=Path('../results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();EPS=1e-7
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'));s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('# Independent tiny brute-force')],'source SAT helper','exec'))
P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])

X=read('sourceFloat32');F=read('faces').astype(int).reshape(-1,3);qpath=D/sys.argv[1];ang=float(sys.argv[2]);z=np.fromfile(qpath,'<f4').reshape(-1,3);assert z.shape==X.shape
S0=Path('/tmp/stock-native1100');rr=json.load(open(S0/'receipt.json'));assert rr['allPassed'] and len(rr['source'])==17;pose=next(x for x in rr['poses']if x['angle']==ang)
def get(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
def contacts(v,fa,w,fb):
 a=v[fa].astype(float)/S;b=w[fb].astype(float)/S;h=set();u=set();count=0
 for ii,jj in broad(a,b):
  count+=len(ii)
  for st in range(0,len(ii),3000):
   i=ii[st:st+3000];j=jj[st:st+3000];ok=sat(a[i],b[j])<=EPS
   for x,y in zip(i[ok],j[ok]):
    ty,_=classify(v[fa[x]],w[fb[y]]);pair=(int(x),int(y))
    if ty=='degenerate':u.add(pair)
    elif ty!='separated':h.add(pair)
 return h,u,count
res={'scope':__doc__,'candidateSHA':H(qpath.read_bytes()),'angle':ang,'sourceSHA':H(X.tobytes()),'rows':[],'releaseReady':False}
for r in rr['source']:
 k=r['id']
 if k=='v59Lat':continue
 if len(sys.argv)>3 and k not in sys.argv[3:]:continue
 w=get(S0,pose['files'][k],'<f4');t=get(S0/'reference',r['files']['rest'],'<f4');g=get(S0/'reference',r['files']['faces'],'<u4')
 cache=Path('../../work1100/results')/('low-rest-pairs-'+k+'1100.npz')
 if cache.exists():
  q=np.load(cache);assert str(q['latSHA'])==H(X.tobytes())and str(q['stockSHA'])==H(t.tobytes());a=set(map(tuple,q['pairs'].tolist()));u0=set(map(tuple,q['uncertain'].tolist()));n0=int(q['broad'])
 else:
  a,u0,n0=contacts(X,F,t,g);np.savez_compressed(cache,latSHA=H(X.tobytes()),stockSHA=H(t.tobytes()),pairs=np.array(sorted(a),np.int64).reshape(-1,2),uncertain=np.array(sorted(u0),np.int64).reshape(-1,2),broad=n0)
 b,u1,n1=contacts(z,F,w,g);added=b-a;removed=a-b
 row={'muscle':k,'poseSHA':pose['files'][k]['sha'],'before':len(a),'after':len(b),'added':len(added),'removed':len(removed),'uncertainBefore':len(u0),'uncertainAfter':len(u1),'addedPairs':sorted(added),'removedPairs':sorted(removed),'broadBefore':n0,'broadAfter':n1};res['rows'].append(row);print({k:v for k,v in row.items() if not k.endswith('Pairs')},flush=True);(D/(qpath.stem+'-stock-neighbors1130.json')).write_text(json.dumps(res,indent=2))
