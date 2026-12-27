"""Source-native chart neighboring temporal face-turn guard. Exact saved
knots, piecewise linear geometry, compare the oriented normal to both
interval endpoint normals, not anatomical rest orientation. No physical,
clinical, all-muscle or release certification."""
from pathlib import Path as P
import numpy as np,hashlib,json,zipfile,sys,time
H=lambda p:hashlib.file_digest(open(p,'rb'),'sha256').hexdigest()
p=P(sys.argv[1]);expected=sys.argv[2];out=P(sys.argv[3]);assert H(p)==expected
m=np.load(p);F=m['sourceFaces'].astype('int64');A=m['anglesDeg'];R=m['rest'];assert np.all(np.diff(A)>0)
def uvs(x):return x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]]
def dot(a,b):return np.einsum('ij,ij->i',a,b)
def minimum(a,b,c): # quadratic in t; exact polynomial extrema evaluated in double precision
    v=np.minimum(a,a+b+c);t=np.divide(-b,2*c,out=np.zeros_like(b),where=c>0);ok=(c>0)&(t>0)&(t<1);v[ok]=np.minimum(v[ok],a[ok]+b[ok]*t[ok]+c[ok]*t[ok]**2);return v
rows=[];counts=np.zeros(len(F),dtype='int32');t0=time.monotonic()
with zipfile.ZipFile(p) as z:
 with z.open('nodesWorldFloat32.npy') as f:
  ver=np.lib.format.read_magic(f);shape,fort,dt=(np.lib.format.read_array_header_1_0(f)if ver==(1,0)else np.lib.format.read_array_header_2_0(f));assert shape==(len(A),len(R),3)and not fort and dt==np.dtype('<f4')
  nb=len(R)*3*dt.itemsize
  def frame():
   b=f.read(nb);assert len(b)==nb;return np.frombuffer(b,dtype=dt).reshape(-1,3).astype('float64')
  q=frame();u,v=uvs(q);n0=np.cross(u,v);d0=dot(n0,n0);assert (d0>0).all()
  for i in range(1,len(A)):
   x=frame();U,V=uvs(x);n1=np.cross(U,V);d1=dot(n1,n1);assert (d1>0).all();du=U-u;dv=V-v;c1=np.cross(u,dv)+np.cross(du,v);c2=np.cross(du,dv)
   cosine=dot(n0,n1)/np.sqrt(d0*d1)
   # Relative temporal dot normal through whole interval, normalized by endpoints' squared normal lengths.
   l0=minimum(np.ones_like(d0),dot(n0,c1)/d0,dot(n0,c2)/d0)
   l1=minimum(dot(n1,n0)/d1,dot(n1,c1)/d1,dot(n1,c2)/d1)
   bad=(l0<=1e-8)|(l1<=1e-8);counts+=bad;r=dict(lo=float(A[i-1]),hi=float(A[i]),minEndpointCos=float(cosine.min()),minStartNormalizedDot=float(l0.min()),minEndNormalizedDot=float(l1.min()),unresolvedFaceIds=np.flatnonzero(bad).tolist())
   r['passing']=not r['unresolvedFaceIds'];rows.append(r)
   if i%100==0 or not r['passing']:print(i,r['lo'],r['hi'],r['minEndpointCos'],r['minStartNormalizedDot'],r['minEndNormalizedDot'],len(r['unresolvedFaceIds']),flush=True)
   q,u,v,n0,d0=x,U,V,n1,d1
  assert f.read(1)==b''
result=dict(scope=__doc__,chartSHA=expected,faces=len(F),storedKnots=len(A),modeledIntervals=len(rows),allPassing=all(x['passing']for x in rows),minimumEndpointCos=min(x['minEndpointCos']for x in rows),minimumNormalizedDot=min(min(x['minStartNormalizedDot'],x['minEndNormalizedDot'])for x in rows),uniqueUnresolvedFaces=np.flatnonzero(counts).tolist(),unresolvedIntervalCount=sum(not x['passing']for x in rows),rows=rows,releaseReady=False)
out.write_text(json.dumps(result,indent=2));print('COMPLETE', {k:v for k,v in result.items()if k not in ['rows','uniqueUnresolvedFaces','scope']},'unique bad',len(result['uniqueUnresolvedFaces']),'s',time.monotonic()-t0,flush=True)
