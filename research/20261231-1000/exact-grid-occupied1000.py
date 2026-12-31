"""Exact dyadic per-tetra material certificate, not numerical SVD.
Every binary64 chart node is interpreted as an exact rational. Sylvester
principal-minor PSD tests certify all singular and all-plane area bounds;
integer determinant certifies volume and positive orientation. No claim of
global injectivity, complete contact, continuum or physical-device acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,itertools,math,importlib.util
P=Path(sys.argv[1]);q=np.load(P);Y=q['field'];n=q['n'];h=float(q['step']);H=lambda b:hashlib.sha256(b).hexdigest();hr,hd=h.as_integer_ratio();assert hr>0
rat=[float(x).as_integer_ratio()for x in Y.ravel()];den=max(d for _,d in rat);assert all(den%d==0 for _,d in rat);I=[tuple(rat[3*i+j][0]*(den//rat[3*i+j][1])*hd for j in range(3))for i in range(len(Y))];K=den*hr;K2=K*K;K3=K2*K
def sub(a,b):return tuple(x-y for x,y in zip(a,b))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def cross(a,b):return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def det(C):return dot(C[0],cross(C[1],C[2]))
def psd(M):
 if any(M[i][i]<0 for i in range(3)):return False
 if any(M[i][i]*M[j][j]<M[i][j]*M[j][i] for i in range(3)for j in range(i)):return False
 return det(M)>=0
def gram(C):return [[dot(C[i],C[j])for j in range(3)]for i in range(3)]
def interval(C,den2):
 G=gram(C);return psd([[4*G[i][j]-(den2 if i==j else 0)for j in range(3)]for i in range(3)]),psd([[(4*den2 if i==j else 0)-G[i][j]for j in range(3)]for i in range(3)])
stride=np.array([n[1]*n[2],n[2],1]);allstarts=np.indices(tuple(n-1)).reshape(3,-1).T@stride
proof=None
if 'retained' in q.files:
 spec=importlib.util.spec_from_file_location('occ',Path(__file__).with_name('material-occupancy1000.py'));m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
 D=Path('/tmp/native-lat-field0200');M=json.load(open(D/'manifest.json'))
 def rd(k):
  a=M['files'][k];b=(D/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
 ix=q['sourceIndices'];F=rd('faces').astype(int);mask=np.isin(F[:,0],ix);f=np.searchsorted(ix,F[mask]);assert np.array_equal(ix[f],F[mask])
 retained,boundary,proof=m.occupancy(rd('sourceFloat32')[ix],f,q['lo'],n,h)
 assert np.array_equal(retained,q['retained']) and np.array_equal(boundary,q['boundary'])
 starts=allstarts[retained.ravel()];surf=boundary.ravel()[retained.ravel()]
else:starts=allstarts;surf=np.ones(len(starts),bool)
fails=[0]*5;rows=[];bad=[];t=time.time()
for perm in itertools.permutations(range(3)):
 cnt=[0]*5
 for k,issurf in zip(starts,surf):
  k=int(k);C=[None]*3;i=k
  for ax in perm:
   j=i+int(stride[ax]);C[ax]=sub(I[j],I[i]);i=j
  d=det(C);sl,su=interval(C,K2);cof=[cross(C[1],C[2]),cross(C[2],C[0]),cross(C[0],C[1])];al,au=interval(cof,K2*K2);r=[not(K3<=2*d<=4*K3),not sl,not su,bool(issurf and not al),bool(issurf and not au)]
  for j,b in enumerate(r):cnt[j]+=b
  if any(r)and len(bad)<100:bad.append({'cell':k,'perm':perm,'violations':r})
 rows.append({'perm':perm,'cells':len(starts),'failures':cnt});fails=[a+b for a,b in zip(fails,cnt)]
q0={'scope':__doc__,'fieldSHA':H(Y.tobytes()),'fileSHA':H(P.read_bytes()),'stepMm':h,'dims':n.tolist(),'tets':6*len(starts),'surfaceTets':6*int(surf.sum()),'occupancy':proof,'failureCountsVolumeSingularMinMaxPlaneAreaMinMax':fails,'allPassed':not any(fails),'firstFailures':bad,'rows':rows,'seconds':time.time()-t,'releaseReady':False}
P.with_name(P.stem+'-exact-material.json').write_text(json.dumps(q0,indent=2));print(q0['allPassed'],fails,q0['seconds'],flush=True)
