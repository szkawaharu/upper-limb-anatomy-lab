"""Exact 101deg local contact patch: harmonic interior and local tetra-volume comparison.
Numerical diagnostic, not material/clinical/continuity or release certification."""
import numpy as np,json,hashlib,zipfile,zlib,gzip,io,sys
from pathlib import Path
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
R=Path('research');O=Path('test-results/v077-stage2-independent-0630');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
def pack(name):
 m=json.loads((R/f'v077-20261229-0530-{name}-manifest.json').read_text());a=[]
 for p in m['parts']:
  b=(R/p['name']).read_bytes();assert len(b)==p['bytes']and H(b)==p['sha256'];a.append(b)
 b=b''.join(a);assert len(b)==m['bytes']and H(b)==m['sha256'];return b,m
z,m=pack('restsafe-topology');N=np.load(io.BytesIO(z));V=N['positionsMm'];F=N['faces'].astype(int)
raw,man=pack('restsafe-linear');row=next(x for x in man['rows']if x['elev']==101);a=raw[row['offset']:row['offset']+row['packedBytes']];assert H(a)==row['packedSHA'];b=zlib.decompress(a);assert H(b)==row['sha256']
Cbytes=(R/'v077-20261229-0600-101-contact-volume-stage2.f32').read_bytes()
Ibytes=(R/'v077-20261229-0600-101-contact-volume-stage2-interior.npz').read_bytes()
assert H(Cbytes)=='6873402868ffaf0389ffd5719b9d13f683126d6f4d2d3656da4fd8803cd8f182'
assert H(Ibytes)=='aea934b2cef1929a8b20443f86d4ac6e5ff77b8dc44cb18eaec6f45581631880'
B=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/.00555;C=np.frombuffer(Cbytes,'<f4').reshape(-1,3).astype(float)/.00555
saved=np.load(io.BytesIO(Ibytes))['nodesMm']
raw=Path(sys.argv[1]).read_bytes();assert H(raw)=='135518ba25cc636f83b0b141118ea4cd0e384ab1683b371c254fc80b6184d24b';Z=zipfile.ZipFile(io.BytesIO(raw))
Q=lambda x:np.quantile(x,[0,.01,.05,.5,.95,.99,1]).tolist()
def volsurf(X,F):
 Y=X-X.mean(0);return float(np.einsum('ij,ij->i',Y[F[:,0]],np.cross(Y[F[:,1]],Y[F[:,2]])).sum()/6)
def grad(V,T):return np.stack([V[T[:,j]]-V[T[:,0]]for j in [1,2,3]],axis=2)
def detc(a,b,c):return np.einsum('ij,ij->i',a,np.cross(b,c))
def detext(A,D):
 a,b,c=[A[:,:,i]for i in range(3)];u,v,w=[D[:,:,i]for i in range(3)]
 k0=detc(a,b,c);k1=detc(u,b,c)+detc(a,v,c)+detc(a,b,w);k2=detc(u,v,c)+detc(u,b,w)+detc(a,v,w);k3=detc(u,v,w)
 lo=np.minimum(k0,k0+k1+k2+k3);hi=np.maximum(k0,k0+k1+k2+k3)
 disc=(2*k2)**2-12*k3*k1
 for sign in [-1,1]:
  mask=(disc>=0)&(abs(k3)>1e-15);t=np.full(len(k0),np.nan);t[mask]=(-2*k2[mask]+sign*np.sqrt(disc[mask]))/(6*k3[mask]);j=(t>0)&(t<1);y=k0[j]+t[j]*(k1[j]+t[j]*(k2[j]+t[j]*k3[j]));lo[j]=np.minimum(lo[j],y);hi[j]=np.maximum(hi[j],y)
 mask=(abs(k3)<=1e-15)&(abs(k2)>1e-15);t=np.full(len(k0),np.nan);t[mask]=-k1[mask]/(2*k2[mask]);j=(t>0)&(t<1);y=k0[j]+t[j]*(k1[j]+t[j]*(k2[j]+t[j]*k3[j]));lo[j]=np.minimum(lo[j],y);hi[j]=np.maximum(hi[j],y)
 return lo,hi
rows=[]
for variant in ['boundary','volume20']:
 name=next(x for x in Z.namelist()if x.endswith(variant+'-tets.npz'));n=np.load(io.BytesIO(Z.read(name)));W=n['nodesMm'];T=n['elements'].astype(int);I=n['tetBoundaryIndices'].astype(int);idx=n['sourceBoundaryIndices'].astype(int)
 assert np.max(np.linalg.norm(W[I]-V[idx],axis=1))<1e-7;vm=np.full(len(V),-1,int);vm[idx]=np.arange(len(idx));G=vm[F[(vm[F]>=0).all(1)]]
 X=grad(W,T);det0=np.linalg.det(X);inv=np.linalg.inv(X);vol=abs(det0)/6;assert (vol>1e-12).all()
 g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr();Ii=np.setdiff1d(np.arange(len(W)),I)
 solver=splu(K[Ii][:,Ii].tocsc()) if len(Ii) else None
 P=[]
 cases=[('linear_harmonic',B,None),('candidate_harmonic',C,None)]
 if variant=='volume20': cases.append(('candidate_exact_saved_interior',C,saved))
 for mode,Y,S in cases:
  X=W.copy();X[I]=Y[idx]
  if S is not None:
   assert S.shape==W.shape and np.array_equal(S[I],Y[idx]);X=S.copy()
  elif len(Ii):X[Ii]=solver.solve(-K[Ii][:,I]@Y[idx])
  assert np.array_equal(X[I],Y[idx]);A=np.einsum('tij,tjk->tik',grad(X,T),inv);J=np.linalg.det(A);P.append((mode,X,A,J))
 j0=P[0][3];bad=lambda j:np.maximum(.95-j,0)+np.maximum(j-1.05,0)
 for mode,X,A,j in P:
  boundary=np.isin(T,I).all(1);lo,hi=detext(P[0][2],A-P[0][2])
  ss={'variant':variant,'case':mode,'tetCount':len(T),'internalNodes':len(Ii),'nonpositive':int((j<=0).sum()),'nonpositiveBoundaryOnly':int(((j<=0)&boundary).sum()),'nonpositiveRestVolumeFrac':float(vol[j<=0].sum()/vol.sum()),'bandOut':int((bad(j)>0).sum()),'bandOutRestVolumeFrac':float(vol[bad(j)>0].sum()/vol.sum()),'signedTotalRatio':float(np.sum(vol*j)/vol.sum()),'newNonpositive':int(((j<=0)&(j0>0)).sum()),'relativeWorse':int((bad(j)>bad(j0)+1e-5).sum()),'interpolationOnlyNewNonpositive':int(((lo<=0)&(j0>0)&(j>0)).sum()),'closureError':abs(np.sum(vol*j)-volsurf(X[I],G))/abs(volsurf(X[I],G))}
  rows.append(ss);print(json.dumps(ss),flush=True)
from PIL import Image
zbytes=Path(sys.argv[2]).read_bytes();assert H(zbytes)=='931b24e2f5ed89cdb6d40e9ccb0f3128bfda1ac7cc85e31b82e4355ddff7b76e';Z2=zipfile.ZipFile(io.BytesIO(zbytes));R2=json.loads(Z2.read(next(k for k in Z2.namelist()if k.endswith('receipt.json'))));f=R2['frames'][0];assert R2['complete'] and f['elev']==101
posterior=next(x for x in f['local'] if x['id']=='v60DeltPost');assert posterior['correctedReceipt']['sha']==H(Cbytes) and posterior['fixedRaw']==561 and all(x['exact'] for x in posterior['uploads'].values())
def img(tag):
 data=Z2.read(next(k for k in Z2.namelist()if k.endswith('101-'+tag+'.png')));return np.asarray(Image.open(io.BytesIO(data)).convert('RGB')).astype(int),H(data)
tags=['ordinary','ordinary-return','stock','stock-return','postlinear','postcorrected','stock-shoulder','postlinear-shoulder','postcorrected-shoulder'];A={k:img(k)for k in tags}
def diff(a,b):return int(np.any(A[a][0]!=A[b][0],axis=2).sum())
def mask(k):
 r,g,b=A[k][0].transpose(2,0,1);m=(r>g*1.5)&(b>g*1.5)&(r>45)&(b>45);yy,xx=np.where(m);return {'pixels':len(xx),'left':int(xx.min()),'right':int(xx.max()),'top':int(yy.min()),'bottom':int(yy.max())}
images={'pngSha':{k:A[k][1]for k in tags},'stockReturnDiff':diff('stock','stock-return'),'ordinaryReturnDiff':diff('ordinary','ordinary-return'),'normalStockVsLinear':diff('stock','postlinear'),'normalLinearVsCandidate':diff('postlinear','postcorrected'),'highlightLinearVsCandidate':diff('postlinear-shoulder','postcorrected-shoulder'),'masks':{k:mask(k)for k in tags[-3:]},'candidateShape':posterior['correctedReceipt']['shape'],'linearShape':posterior['shapes']['linear']}
assert images['stockReturnDiff']==0 and images['ordinaryReturnDiff']==0
print(json.dumps(images),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':'Independent exact static alternate interior and actual stored screenshot diagnostic; not clinical or continuous joint proof','volumes':rows,'images':images,'complete':True,'releaseReady':False},indent=2))
