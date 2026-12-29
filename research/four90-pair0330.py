"""Four exact simultaneous p90 endpoint triangles, rest-relative static diagnostic.
Conservative complete sphere/AABB broad phase; vectorized SAT and VTK witness.
No local material, full body, continuous, or medical/release certification."""
from pathlib import Path
import json,zlib,base64,hashlib,sys,itertools,time
import numpy as np
from scipy.spatial import cKDTree
import vtk
H=lambda b:hashlib.sha256(b).hexdigest()
S=.00555; EPS=1e-7; N=lambda x:np.linalg.norm(x,axis=-1)
R=Path('research');D=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/four90-0330')
O=Path(sys.argv[2] if len(sys.argv)>2 else '/tmp/four90-pair0330');O.mkdir(exist_ok=True,parents=True)
def unpack(name):
 m=json.loads((R/name).read_text());raw=zlib.decompress(base64.b64decode(''.join((R/p).read_text() for p in m['parts'])));assert H(raw)==m['payloadSha256']
 q=json.loads(raw);out={}
 for f in q['files']:
  z=zlib.decompress(base64.b64decode(f['data']));assert H(z)==f['sha256'] and len(z)==f['bytes'];out[f['name']]=z
 return out
def sat(A,B):
 # Translate both triangles to a shared local origin to reduce cancellation.
 orig=A[:,0:1,:];A=A-orig;B=B-orig
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B
 na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1])
 axes=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],1)
 ln=N(axes);ax=axes/np.maximum(ln[:,:,None],1e-30)
 pa=np.einsum('nvi,nki->nkv',A,ax);pb=np.einsum('nvi,nki->nkv',B,ax)
 gap=np.maximum(pa.min(2)-pb.max(2),pb.min(2)-pa.max(2));gap[ln<1e-10]=-np.inf
 return gap.max(1)
tri=vtk.vtkTriangle.TrianglesIntersect
assert tri([0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[.2,.2,-1.],[.2,.2,1.],[.7,.2,0.])==1
assert tri([0.,0.,0.],[1.,0.,0.],[0.,1.,0.],[2.,2.,0.],[3.,2.,0.],[2.,3.,0.])==0
def broad(A,B):
 # A full bounding sphere around each triangle, B partitioned by radius
 # so a single large triangle cannot dominate every query. Bins disjoint.
 ac=A.mean(1);ar=N(A-ac[:,None]).max(1);bc=B.mean(1);br=N(B-bc[:,None]).max(1)
 al,ah=A.min(1),A.max(1);bl,bh=B.min(1),B.max(1)
 good=((al<=bh.max(0)+EPS)&(bl.min(0)<=ah+EPS)).all(1)
 ai=np.flatnonzero(good)
 goodb=((bl<=ah.max(0)+EPS)&(al.min(0)<=bh+EPS)).all(1)
 bi=np.flatnonzero(goodb);bins=np.frexp(np.maximum(br[bi],1e-14))[1]
 for b in np.unique(bins):
  ids=bi[bins==b];tree=cKDTree(bc[ids]);upper=br[ids].max()
  for st in range(0,len(ai),400):
   ii0=ai[st:st+400];ls=tree.query_ball_point(ac[ii0],ar[ii0]+upper+EPS)
   ii=np.repeat(ii0,[len(x) for x in ls]);jj=ids[np.concatenate([np.asarray(v,int) for v in ls])]
   if not len(ii):continue
   ok=N(ac[ii]-bc[jj])<=ar[ii]+br[jj]+EPS
   ii,jj=ii[ok],jj[ok];ok=((al[ii]<=bh[jj]+EPS)&(bl[jj]<=ah[ii]+EPS)).all(1)
   ii,jj=ii[ok],jj[ok]
   if len(ii):yield ii,jj
def pair(A,B):
 h=set();u=set();num=0;deg=0
 for ii,jj in broad(A,B):
  num+=len(ii)
  for k in range(0,len(ii),3000):
   i=ii[k:k+3000];j=jj[k:k+3000];a=A[i];b=B[j];g=sat(a,b);possible=g<=EPS
   for x,y,ta,tb in zip(i[possible],j[possible],a[possible],b[possible]):
    if min(N(np.cross(ta[1]-ta[0],ta[2]-ta[0])),N(np.cross(tb[1]-tb[0],tb[2]-tb[0])))<1e-10:
     deg+=1;u.add((int(x),int(y)));continue
    if tri(*ta.tolist(),*tb.tolist()):h.add((int(x),int(y)))
    else:u.add((int(x),int(y)))
 return h,u,num,deg
# Independent tiny brute-force completeness test (includes extreme triangle).
rng=np.random.default_rng(3320)
A=rng.normal(size=(80,3,3));B=rng.normal(size=(120,3,3));B[0,0]*=1000
ii,jj=np.where(((A.min(1)[:,None]<=B.max(1)[None]+EPS)&(B.min(1)[None]<=A.max(1)[:,None]+EPS)).all(2))
ac=A.mean(1);bc=B.mean(1);ar=N(A-ac[:,None]).max(1);br=N(B-bc[:,None]).max(1);ok=N(ac[ii]-bc[jj])<=ar[ii]+br[jj]+EPS
expected=set(zip(ii[ok],jj[ok]));actual=set((int(i),int(j)) for a,b in broad(A,B) for i,j in zip(a,b));assert actual==expected
assert sat(np.array([[[0,0,0],[1,0,0],[0,1,0]]],float),np.array([[[2,2,0],[3,2,0],[2,3,0]]],float))[0]>EPS
cfg=json.loads((D/'four90.json').read_text());src=unpack('v077-20261229-0100-source-rest-manifest.json')
pin=json.loads(unpack('v077-20261229-0100-trap90-absolute-manifest.json')['exact90-pin-proof.json'])
nativePath=R/'20261229-2330/native-lat-source2330.npz';assert H(nativePath.read_bytes())=='e497ca916dd6dc635b65f0050b39409d13deca011c44956e4269fe9ff1196828'
native=np.load(nativePath);reg={}
for r in cfg['rows']:
 k=r['kind'];b=(D/r['v']).read_bytes();fb=(D/r['f']).read_bytes();assert H(b)==r['vSHA'] and H(fb)==r['fSHA'];Y=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/S;F=np.frombuffer(fb,'<u4').reshape(-1,3).astype(int)
 if k=='lat':
  X=native['X'];assert np.array_equal(F,native['F'])
  pins=np.fromfile('/tmp/native-lat-field0200/pins.bin','<u4');si=np.fromfile('/tmp/native-lat-field0200/sourceIndex.bin','<u4');C=np.zeros(len(X),bool);C[si[pins]]=True
 else:
  X=np.frombuffer(src[k+'-rest.f64'],'<f8').reshape(-1,3);c=np.frombuffer(src[k+'-classes.u8'],'u1');rr=next(x for x in pin['rows'] if x['kind']==k);assert H(X.tobytes())==rr['restSHA'] and H(c.tobytes())==rr['classesSHA'] and H(fb)==rr['fSHA'];C=c>0
 assert X.shape==Y.shape and len(C)==len(X);reg[k]=(X,Y,F,C)
res={'scope':__doc__,'method':'rest/pose identical face IDs; SAT + independent VTK; degenerate/indeterminate conservatively unresolved; not robust directed-rounded mathematical proof','sources':cfg['rows'],'results':[],'releaseReady':False}
for a,b in itertools.combinations(['mid','post','trap','lat'],2):
 t=time.monotonic();X,Y,F,C=reg[a];U,V,G,Dc=reg[b];aa=pair(X[F],U[G]);bb=pair(Y[F],V[G])
 h0,u0,n0,d0=aa;h1,u1,n1,d1=bb;new=h1-h0;removed=h0-h1;unc=u1-u0
 # Count fixed support evidence without claiming it proves infeasibility.
 p=np.asarray(sorted(new),dtype=np.int64).reshape(-1,2);f=F[p[:,0]];g=G[p[:,1]]
 fc=C[f].sum(1);gc=Dc[g].sum(1)
 z={'muscles':[a,b],'restIntersections':len(h0),'posedIntersections':len(h1),'new':len(new),'removed':len(removed),'restUncertain':len(u0),'posedUncertain':len(u1),'newUncertain':len(unc),'restAABB':n0,'poseAABB':n1,'restDegenerate':d0,'poseDegenerate':d1,'newEitherAllFixed':int(((fc==3)|(gc==3)).sum()),'newBothAllFixed':int(((fc==3)&(gc==3)).sum()),'newBothHaveFree':int(((fc<3)&(gc<3)).sum()),'seconds':round(time.monotonic()-t,2)}
 np.savez_compressed(O/(a+'-'+b+'-pairs.npz'),new=p,removed=np.asarray(sorted(removed),dtype=np.int64).reshape(-1,2),uncertain=np.asarray(sorted(unc),dtype=np.int64).reshape(-1,2),fixedCounts=np.c_[fc,gc])
 z['witnessArchiveSHA']=H((O/(a+'-'+b+'-pairs.npz')).read_bytes());res['results'].append(z);print(json.dumps(z),flush=True);(O/'receipt.json').write_text(json.dumps(res,indent=2))
