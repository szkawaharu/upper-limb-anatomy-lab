"""Evaluate every vertex of a fully conforming exact source partition
using the same certified ambient PL map. Rational grid evaluation, exact
child membership and bitwise original owner check. Actual Float32
rendering precision/sliver diagnostics are kept separate from exact map."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,sys,time
from fractions import Fraction as Q
from functools import lru_cache
from collections import Counter
D=Path('../../work1230/protected');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest()
part=np.load(D/'common-source-partition1200.npz');rec=json.load(open(D/'common-source-partition1200.json'));assert not rec['parentEdgePartitionIssues'] and rec['parentCoverage']==rec['sourceFaces']
F=part['faces'];parent=part['parent'];tet=part['tet'];X=part['source'];origN=rec['sourceVertices'];S=Q(111,20000)
assert H(F.tobytes())==rec['facesSHA'] and H(parent.tobytes())==rec['parentsSHA'] and H(tet.tobytes())==rec['tetSHA'] and H(X[:origN].tobytes())==rec['sourceSHA']
gpath=D/sys.argv[1];g=np.load(gpath);W=g['mapped'];lo=tuple(Q.from_float(float(x))for x in g['origin']);n=tuple(map(int,g['sourceShape']));h=Q.from_float(float(g['step']));hi=tuple(lo[j]+h*(n[j]-1)for j in range(3));assert np.array_equal(g['origin'],part['origin']) and float(g['step'])==float(part['step']) and np.array_equal(g['sourceShape'],part['sourceShape'])
cert=json.load(open(D/(gpath.stem+'-exactcertificate.json')));assert H(W.tobytes())==cert['gridSHA'] and cert['injectiveExactPL'] and cert['allVolumeAndDirectionExact']
raw=(D/'common-source-partition1200-exact.json.gz').read_bytes();assert H(raw)==rec['exactCoordinatesGzipSHA']
new=json.loads(gzip.decompress(raw))
assert len(new)==len(X)-origN
coords=[tuple(Q.from_float(float(c))/S for c in x)for x in X[:origN]]
coords.extend(tuple(Q(x)for x in v)for v in new);del new
@lru_cache(None)
def node(k):return tuple(Q.from_float(float(c))for c in W[k])
@lru_cache(None)
def mapq(x):
 if any(x[j]<lo[j]or x[j]>hi[j]for j in range(3)):return x
 k=tuple(min(n[j]-2,int((x[j]-lo[j])//h))for j in range(3));u=[(x[j]-lo[j]-h*k[j])/h for j in range(3)];o=sorted(range(3),key=lambda j:-u[j]);v=[u[j]for j in o];w=[1-v[0],v[0]-v[1],v[1]-v[2],v[2]];assert all(z>=0 for z in w)and sum(w)==1
 p0=list(k);p1=p0.copy();p1[o[0]]+=1;p2=p1.copy();p2[o[1]]+=1;p3=[k[j]+1 for j in range(3)];N=[node(tuple(p))for p in [p0,p1,p2,p3]]
 return tuple(sum(w[i]*N[i][j]for i in range(4))for j in range(3))
# Exact F32 correct round after rational evaluation: Python binary64
# intermediate can double-round only when exactly at a Float32 midpoint.
def f32_exact(q):
 x=np.float32(float(q));a=Q.from_float(float(x))
 if a==q:return x
 y=np.nextafter(x,np.float32(np.inf if a<q else -np.inf),dtype=np.float32)
 b=Q.from_float(float(y));da=abs(a-q);db=abs(b-q)
 if db<da or (db==da and int(y.view(np.uint32))%2==0):return y
 return x
start=time.time();source64=np.empty((len(X),3),float);mapped64=np.empty_like(source64);V=np.empty_like(X);sourceRound=np.empty_like(X);maxRound=0.;srcRoundMax=0.
for i,x in enumerate(coords):
 q=mapq(x);source64[i]=[float(v)for v in x];mapped64[i]=[float(v)for v in q]
 # F64 intermediate is selected fast; check exact rounded neighbors
 # only if exact value lies close to the adjacent F32 midpoint.
 xx=np.asarray([float(c*S)for c in x],dtype='<f4');vv=np.asarray([float(c*S)for c in q],dtype='<f4')
 for j in range(3):
  for arr,c in ((xx,x[j]*S),(vv,q[j]*S)):
   a=float(arr[j]);z=float(c);direction=np.float32(np.inf if a<z else -np.inf);b=float(np.nextafter(arr[j],direction,dtype=np.float32));mid=(a+b)*.5
   if abs(z-mid)<=4*np.finfo(float).eps*max(abs(z),abs(mid),1e-30):arr[j]=f32_exact(c)
 sourceRound[i]=xx;V[i]=vv
 if i%50000==0:print('mapped',i,'of',len(X),'sec',round(time.time()-start,1),flush=True)
assert np.array_equal(sourceRound[:origN],X[:origN])
# Source partition used ordinary float intermediate when storing display
# coordinates; correct rounding above is authoritative.
sourceDifferent=int(np.any(sourceRound!=X,axis=1).sum())
# Independently check every child assigned to a single affine region.
# Exact rational checks near boundaries; fast strict inequalities otherwise.
oDecode={i:tuple(np.unravel_index(i,(3,3,3)))for i in [5,7,11,15,19,21]}
# use actual permutation IDs to avoid mistaken hard-coded encoding.
import itertools
oDecode={int(np.ravel_multi_index(o,(3,3,3))):o for o in itertools.permutations(range(3))}
outside=tet[:,0]==-1;inside=tet[:,0]>=0;deg=tet[:,0]==-2
outpts=source64[F[outside]];lo64=np.array(lo,float);hi64=np.array(hi,float)
outMargin=np.max(np.maximum(lo64-outpts.max(1),outpts.min(1)-hi64),axis=1)
outbad=np.flatnonzero(outMargin< -1e-9);assert not len(outbad),(len(outbad),outbad[:8])
# Verify exact boundary cases (strict outside already certified with a
# margin >> binary64 conversion error).
outidx=np.flatnonzero(outside);outexact=outidx[outMargin<=1e-9]
for i in outexact:
 a=[coords[int(j)]for j in F[i]]
 assert any(all(x[k]<=lo[k]for x in a)or all(x[k]>=hi[k]for x in a)for k in range(3)),('outside face',int(i))
idx=np.flatnonzero(inside);ord0=np.array([oDecode[int(tet[i,3])]for i in idx]);p=source64[F[idx]]-(lo64+float(h)*tet[idx,:3])[:,None,:];u=np.take_along_axis(p,ord0[:,None,:],axis=2)
margins=np.stack([float(h)-u[:,:,0],u[:,:,0]-u[:,:,1],u[:,:,1]-u[:,:,2],u[:,:,2]],axis=2);assert margins.min()>-1e-9
need=np.argwhere(margins.min(2)<=1e-9);cache=set()
for i,j in need:
 fi=int(idx[i]);vi=int(F[fi,j]);key=(vi,*map(int,tet[fi]))
 if key in cache:continue
 cache.add(key);x=coords[vi];k=tet[fi,:3];o=oDecode[int(tet[fi,3])];u=[x[a]-lo[a]-h*int(k[a]) for a in o];assert h>=u[0]>=u[1]>=u[2]>=0,(fi,vi,k,u)
print('exact membership completed',len(outexact),len(cache),'elapsed',round(time.time()-start,1),flush=True)
# Equality of original buffer pins against previous exact-owner test.
m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,a['dtype']).reshape(a['shape'])
pins=rd('sourceIndex')[rd('pins')];owners=rd('owners');mode='slide'if 'slide'in gpath.name else 'fixed';sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool)
prior=g['position'];same=np.array_equal(V[pins[sel]],prior[pins[sel]]);assert same
origChanged=int(np.any(V[:origN]!=prior,axis=1).sum())
N=lambda x:np.linalg.norm(x,axis=-1)
sv64=source64[F];mv64=mapped64[F];actual=V.astype(float)[F]/float(S);rounded=sourceRound.astype(float)[F]/float(S)
def crossnorm(a):return N(np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0]))
sa=crossnorm(sv64);sf=crossnorm(rounded);pa=crossnorm(mv64);pf=crossnorm(actual)
ratio=np.divide(pf,sa,out=np.ones_like(pf),where=sa>0);badArea=np.flatnonzero(((ratio<.5)|(ratio>2))&(sa>0))
# Stable direction computation per exact source child.
b=sv64[:,1]-sv64[:,0];c=sv64[:,2]-sv64[:,0];l=N(b);d=np.divide(np.sum(b*c,1),l,out=np.zeros_like(l),where=l>0);hh=np.divide(sa,l,out=np.zeros_like(l),where=l>0);valid=(l>0)&(hh>0)
J=np.stack([(actual[valid,1]-actual[valid,0])/l[valid,None],(actual[valid,2]-actual[valid,0]-d[valid,None]*(actual[valid,1]-actual[valid,0])/l[valid,None])/hh[valid,None]],axis=2)
z=np.linalg.svd(J,compute_uv=False);badDir=np.flatnonzero(valid)[(z[:,0]>2)|(z[:,1]<.5)]
edges0=N(sv64-sv64[:,[1,2,0]]);edges1=N(actual-actual[:,[1,2,0]]);er=np.divide(edges1,edges0,out=np.ones_like(edges1),where=edges0>0);edgeBad=int(((er<.5)|(er>2)).sum())
r={'scope':__doc__,'mode':mode,'gridSHA':cert['gridSHA'],'originalVertices':origN,'totalVertices':len(X),'childFaces':len(F),'exactChildMembership':True,'exactMembershipVertexTetraPairsChecked':len(cache),'outsideExactChildChecks':len(outexact),'retainedDegenerateParents':int(deg.sum()),'ownerFloat32Exact':same,'originalFloat32DifferencesVsPrior':origChanged,'sourceFloat32CorrectRoundingDifferences':sourceDifferent,'maxSourceFloat32RoundoffMm':float(N(sourceRound.astype(float)/float(S)-source64).max()),'maxPoseFloat32RoundoffMm':float(N(V.astype(float)/float(S)-mapped64).max()),'sourceRoundedDegenerateChildren':int(((sf==0)&(sa>0)).sum()),'poseRoundedDegenerateChildren':int(((pf==0)&(sa>0)).sum()),'actualEdgeViolations':edgeBad,'actualAreaViolations':len(badArea),'actualDirectionViolations':len(badDir),'actualAreaViolationParents':int(np.unique(parent[badArea]).size),'actualDirectionViolationParents':int(np.unique(parent[badDir]).size),'positionSHA':H(V.tobytes()),'facesSHA':H(F.tobytes()),'releaseReady':False}
stem='conforming-common-'+mode+'1200';(D/(stem+'.f32')).write_bytes(V.tobytes());(D/(stem+'.json')).write_text(json.dumps(r,indent=2))
np.savez_compressed(D/(stem+'-diagnostic.npz'),source64=source64,mapped64=mapped64,sourceRound=sourceRound,badArea=badArea,badDirection=badDir)
print(r,flush=True)
