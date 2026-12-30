"""Direct evaluation of the exact common-map source partition at an
actual sampled rig. Use exact rational barycentric weights and stored
binary64 grid coefficients, then correctly rounded Float64 and two
Float32 values (high + low). Represented sum must be exactly binary64,
verified by error-free FastTwoSum. No R1 coordinate nudges, no nonlinear
motion or GPU/clinical/physical-device acceptance."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,time
from fractions import Fraction as Q
from functools import lru_cache
D=Path('work1900advance');B=D/'expanded-source';P=Path('/tmp/native-lat-field0200');S=Q(111,20000);H=lambda b:hashlib.sha256(b).hexdigest()
angle=float(sys.argv[1]);mode=sys.argv[2];O=Path('work1900higher')/f'independent-tent-{angle:g}';O.mkdir(exist_ok=True)
part=np.load(B/'compact-common-partition1200.npz');used=part['used'];rec=json.load(open(B/'common-source-partition1200.json'));n0=rec['sourceVertices'];new=json.loads(gzip.decompress((B/'common-source-partition1200-exact.json.gz').read_bytes()));m=json.load(open(P/'manifest.json'))
def rd(k):
 r=m['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');assert H(X0.tobytes())==rec['sourceSHA'];src=[tuple(Q.from_float(float(x))/S for x in v)for v in X0]+[tuple(Q(x)for x in v)for v in new];grids={}
tag='disjunctive' if mode=='fixed' else 'minslack'
for block in ['main','local']:
 p=D/f'{tag}-field-{mode}-{angle:g}-{block}.npz';g=np.load(p);W=g['mapped'];origin=g['origin'];n=tuple(map(int,g['sourceShape']));step=float(g['step'])
 if block=='main':ownerRef=g['position']
 lo=tuple(Q.from_float(float(x))for x in origin);h=Q.from_float(step);hi=tuple(lo[k]+h*(n[k]-1)for k in range(3));grids[block]=(W,lo,h,n,hi)
# Adjacent lattice blocks may share an identity boundary plane.
assert any(grids['main'][1][k]>=grids['local'][4][k] or grids['local'][1][k]>=grids['main'][4][k] for k in range(3))
for W,lo,h,n,hi in grids.values():
 coords=np.stack(np.unravel_index(np.arange(np.prod(n)),n),1);bound=((coords==0)|(coords==np.array(n)-1)).any(1);identity=np.asarray(lo,float)+coords*float(h);assert np.array_equal(W.reshape(-1,3)[bound],identity[bound])
@lru_cache(None)
def node(block,k):return tuple(Q.from_float(float(x))for x in grids[block][0][k])
@lru_cache(None)
def mapq(x):
 for block,(W,lo,h,n,hi) in grids.items():
  if any(x[j]<lo[j]or x[j]>hi[j]for j in range(3)):continue
  k=tuple(min(n[j]-2,int((x[j]-lo[j])//h))for j in range(3));u=[(x[j]-lo[j]-h*k[j])/h for j in range(3)];o=sorted(range(3),key=lambda j:-u[j]);v=[u[j]for j in o];w=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];assert all(a>=0 for a in w)and sum(w)==1
  a=list(k);b=a.copy();b[o[0]]+=1;c=b.copy();c[o[1]]+=1;d=[k[j]+1 for j in range(3)];N=[node(block,tuple(z))for z in [a,b,c,d]]
  return tuple(sum(w[j]*N[j][i]for j in range(4))for i in range(3))
 return x
fine=np.load(D/f'{tag}-fine-{mode}-{angle:g}.npz');FW=fine['displacement'];fl=tuple(Q.from_float(float(x))for x in fine['origin']);fh=Q.from_float(float(fine['step']));fn=tuple(map(int,fine['sourceShape']));fu=tuple(fl[j]+fh*(fn[j]-1)for j in range(3))
@lru_cache(None)
def fineNode(k):return tuple(Q.from_float(float(x))for x in FW[k])
@lru_cache(None)
def fineq(x):
 if any(x[j]<fl[j]or x[j]>fu[j]for j in range(3)):return (Q(0),Q(0),Q(0))
 k=tuple(min(fn[j]-2,int((x[j]-fl[j])//fh))for j in range(3));u=[(x[j]-fl[j]-fh*k[j])/fh for j in range(3)];o=sorted(range(3),key=lambda j:-u[j]);v=[u[j]for j in o];w=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];assert min(w)>=0 and sum(w)==1
 a=list(k);b=a.copy();b[o[0]]+=1;c=b.copy();c[o[1]]+=1;d=[j+1 for j in a];N=[fineNode(tuple(j))for j in [a,b,c,d]]
 return tuple(sum(w[j]*N[j][i]for j in range(4))for i in range(3))
delta=np.load(Path(sys.argv[3])/f'vertex-delta-{mode}.npz');cor={int(i):tuple(Q.from_float(float(v))for v in d)for i,d in zip(delta['indices'],delta['deltaMm'])if np.any(d!=0)}
Z=np.empty((len(used),3),dtype='<f8');t0=time.time()
for j,i in enumerate(used):
 p=mapq(src[int(i)]);f=fineq(src[int(i)]);c=cor.get(j,(Q(0),)*3);Z[j]=[float((v+w+u)*S)for v,w,u in zip(p,f,c)]
 if j%100000==0:print('mapped',j,len(used),'seconds',round(time.time()-t0,1),flush=True)
hi=Z.astype('<f4');lo=(Z-hi.astype(float)).astype('<f4');v=hi.astype(float)+lo.astype(float)
# FastTwoSum residual, exact when |hi|>=|lo|. All represented coordinates
# must be exactly the sum of the two binary32 values in binary64.
assert np.all(abs(hi.astype(float))>=abs(lo.astype(float)));assert np.all(lo.astype(float)-(v-hi.astype(float))==0)
pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool)
# Same true owner positions in the original validated F32 pose. A
# binary64 decoded split can carry an extra residual below the F32 ULP.
# The underlying exact owner node transforms are retained.
owner=np.max(abs(hi[pins[sel]].astype(float)-ownerRef[pins[sel]].astype(float)),initial=0)
assert np.array_equal(hi[pins[sel]],ownerRef[pins[sel]]),(angle,mode,owner)
for label,a in [('hi',hi),('lo',lo),('decoded',v),('f64eval',Z)]:
 f=O/f'{mode}-{label}.bin';a.tofile(f)
out={'scope':__doc__,'angle':angle,'mode':mode,'gridSHA':{**{k:H(v[0].tobytes())for k,v in grids.items()},'fineDisplacement':H(FW.tobytes())},'sourceSHA':rec['sourceSHA'],'facesSHA':H(part['faces'].tobytes()),'vertices':len(v),'highSHA':H(hi.tobytes()),'lowSHA':H(lo.tobytes()),'decodedSHA':H(v.tobytes()),'evalSHA':H(Z.tobytes()),'maxResidualEncodingErrorWorld':float(np.max(abs(v-Z))), 'nonzeroResidual':int((lo!=0).sum()),'exactDecodedBinary64':True,'originalOwnerHighExact':True,'trueOwnerCount':int(sel.sum()),'releaseReady':False}
(O/f'{mode}-split.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
