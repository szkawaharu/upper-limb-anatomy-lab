"""Evaluate first 0.25-degree exact common lattice at the unchanged
contact-conforming source topology. Compact used vertices only, exact rational map + representable F32
encoding. Neutral still a scoped numerical/visual reference, not release."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,time
from fractions import Fraction as Q
from functools import lru_cache
D=Path('../../work1300/results');B=Path('../../work1300/final');O=Path('../../work1300/low025corrected');P=Path('/tmp/native-lat-field0200');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
mode=sys.argv[1];g=np.load(D/f'low025-corrected-{mode}1300.npz');W=g['mapped'];lo=tuple(Q.from_float(float(x))for x in g['origin']);h=Q.from_float(float(g['step']));n=tuple(map(int,g['sourceShape']));hi=tuple(lo[j]+h*(n[j]-1)for j in range(3));cert=json.load(open(D/f'low025-corrected-{mode}1300-exactcertificate.json'));assert cert['injectiveExactPL']and cert['allVolumeAndDirectionExact']and H(W.tobytes())==cert['gridSHA']
m=json.load(open(P/'manifest.json'))
def rd(k):
 r=m['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');rec=json.load(open(B/'common-source-partition1200.json'));raw=(B/'common-source-partition1200-exact.json.gz').read_bytes();assert H(raw)==rec['exactCoordinatesGzipSHA'];new=json.loads(gzip.decompress(raw));p=np.load(B/'compact-common-partition1200.npz');used=p['used']
src=[tuple(Q.from_float(float(x))/S for x in v)for v in X0];src.extend(tuple(Q(x)for x in q)for q in new);del new
@lru_cache(None)
def node(k):return tuple(Q.from_float(float(x))for x in W[k])
@lru_cache(None)
def mapq(x):
 if any(x[j]<lo[j]or x[j]>hi[j]for j in range(3)):return x
 k=tuple(min(n[j]-2,int((x[j]-lo[j])//h))for j in range(3));u=[(x[j]-lo[j]-h*k[j])/h for j in range(3)];o=sorted(range(3),key=lambda j:-u[j]);v=[u[j]for j in o];w=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];assert all(a>=0 for a in w)and sum(w)==1
 p0=list(k);p1=p0.copy();p1[o[0]]+=1;p2=p1.copy();p2[o[1]]+=1;p3=[k[j]+1 for j in range(3)];N=[node(tuple(z))for z in [p0,p1,p2,p3]]
 return tuple(sum(w[j]*N[j][i]for j in range(4))for i in range(3))
def f32(q):
 a=np.float32(float(q));u=float(a);z=float(q);b=np.nextafter(a,np.float32(np.inf if u<z else -np.inf),dtype=np.float32);mid=(u+float(b))*.5
 if abs(z-mid)>4*np.finfo(float).eps*max(abs(z),abs(mid),1e-30):return a
 A=Q.from_float(u);B=Q.from_float(float(b));da,db=abs(A-q),abs(B-q)
 return b if db<da or (da==db and int(b.view(np.uint32))%2==0)else a
old=np.load(B/f'conforming-common-{mode}1200-diagnostic.npz');source64=old['source64'];sourceRound=old['sourceRound'];assert len(source64)==len(src)
Y=np.full_like(source64,np.nan);V=np.empty((len(used),3),dtype='<f4');index=np.full(len(src),-1,int);index[used]=np.arange(len(used));t0=time.time()
for i in used:
 i=int(i);x=src[i];q=mapq(x);Y[i]=[float(v)for v in q]
 if index[i]>=0:V[index[i]]=[f32(v*S)for v in q]
 if i%100000==0:print('mapped',i,len(src),'elapsed',round(time.time()-t0,1),flush=True)
pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);ref=g['position'];err=np.linalg.norm(V[pins[sel]].astype(float)-ref[pins[sel]].astype(float),axis=1)/float(S);assert err.max(initial=0)<1e-5;assert np.array_equal(V[pins[sel]],ref[pins[sel]])
(O/f'compact-common-{mode}1200.f32').write_bytes(V.tobytes());np.savez_compressed(O/f'conforming-common-{mode}1200-diagnostic.npz',source64=source64,mapped64=Y,sourceRound=sourceRound)
r={'scope':__doc__,'mode':mode,'angle':.25,'gridSHA':cert['gridSHA'],'vertices':len(V),'faces':len(p['faces']),'ownerPositionsExact':True,'ownerErrorMm':float(err.max(initial=0)),'positionSHA':H(V.tobytes()),'releaseReady':False};(D/f'low025-corrected-{mode}-eval1300.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
