"""Exact 101deg local contact patch: harmonic interior and local tetra-volume comparison.
Numerical diagnostic, not material/clinical/continuity or release certification."""
import numpy as np,json,hashlib,zipfile,zlib,gzip,io,sys
from pathlib import Path
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
R=Path('research');O=Path('test-results/v077-101-corrected-volume-0600');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
def pack(name):
 m=json.loads((R/f'v077-20261229-0530-{name}-manifest.json').read_text());a=[]
 for p in m['parts']:
  b=(R/p['name']).read_bytes();assert len(b)==p['bytes']and H(b)==p['sha256'];a.append(b)
 b=b''.join(a);assert len(b)==m['bytes']and H(b)==m['sha256'];return b,m
z,m=pack('restsafe-topology');N=np.load(io.BytesIO(z));V=N['positionsMm'];F=N['faces'].astype(int)
raw,man=pack('restsafe-linear');row=next(x for x in man['rows']if x['elev']==101);a=raw[row['offset']:row['offset']+row['packedBytes']];assert H(a)==row['packedSHA'];b=zlib.decompress(a);assert H(b)==row['sha256']
proof=json.loads(gzip.decompress((R/'v077-20261229-0530-final-proof.json.gz').read_bytes()));p=next(x for x in proof['restsafe-bone/receipt.json']['rows']if x['elev']==101 and x['relativeStaticPass']);assert p['actualRestSafeBaseSha']==H(b)
B=np.frombuffer(b,'<u4').reshape(-1,3);C=B.copy();delta=np.array(p['deltaUint32'],dtype='<u4');C[delta[:,0]]=delta[:,1:];assert H(C.tobytes())==p['candidateSha'];B=B.view('<f4').astype(float)/.00555;C=C.view('<f4').astype(float)/.00555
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
 for mode,Y in [('linear',B),('corrected',C)]:
  X=W.copy();X[I]=Y[idx]
  if len(Ii):X[Ii]=solver.solve(-K[Ii][:,I]@Y[idx])
  assert np.array_equal(X[I],Y[idx]);A=np.einsum('tij,tjk->tik',grad(X,T),inv);J=np.linalg.det(A)
  P.append((X,A,J))
 j0=P[0][2];j1=P[1][2];bad=lambda j:np.maximum(.95-j,0)+np.maximum(j-1.05,0)
 b0=bad(j0);b1=bad(j1);changedNodes=I[np.isin(idx,delta[:,0])];touch=np.isin(T,changedNodes).any(1);boundary=np.isin(T,I).all(1);lo,hi=detext(P[0][1],P[1][1]-P[0][1])
 def summary(j):
  return {'nonpositive':int((j<=0).sum()),'nonpositiveBoundaryOnly':int(((j<=0)&boundary).sum()),'nonpositiveRestVolumeFrac':float(vol[j<=0].sum()/vol.sum()),'bandOut':int((bad(j)>0).sum()),'bandOutRestVolumeFrac':float(vol[bad(j)>0].sum()/vol.sum()),'quantiles':Q(j),'signedTotalRatio':float(np.sum(vol*j)/vol.sum())}
 newneg=(j1<=0)&(j0>0);worse=b1>b0+1e-5;newBand=(b1>0)&(b0==0);inpath=(lo<=0)&(j0>0)&(j1>0)
 out={'variant':variant,'tetCount':len(T),'interiorNodes':len(Ii),'changedRawBoundaryVertices':len(changedNodes),'directlyAffectedTets':int(touch.sum()),'base':summary(j0),'candidate':summary(j1),'newNonpositive':int(newneg.sum()),'removedNonpositive':int(((j1>0)&(j0<=0)).sum()),'newBandOut':int(newBand.sum()),'relativeBandWorse':int(worse.sum()),'relativeWorseDirectlyAffected':int((worse&touch).sum()),'newNonpositiveDirectlyAffected':int((newneg&touch).sum()),'newNonpositiveBoundaryOnly':int((newneg&boundary).sum()),'interpolationOnlyNewNonpositive':int(inpath.sum()),'newNonpositiveIds':np.flatnonzero(newneg).tolist(),'newBandOutIds':np.flatnonzero(newBand).tolist(),'candidatePoseSha':p['candidateSha'],'closureErrors':[abs(np.sum(vol*j)-volsurf(Y[idx],G))/abs(volsurf(Y[idx],G))for j,Y in [(j0,B),(j1,C)]],'relativePass':bool(not newneg.any()and not worse.any()and not inpath.any()),'releaseReady':False}
 rows.append(out);print(json.dumps({k:v for k,v in out.items()if k not in ['newNonpositiveIds','newBandOutIds']}),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':len(rows)==2,'releaseReady':False},indent=2))
