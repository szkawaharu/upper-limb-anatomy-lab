"""Compare two independent conforming tetrahedralizations of exact source infraspinatus and harmonic extension of posed surface. No clinical or release claim."""
import numpy as np, json,hashlib,gzip,subprocess,time
from pathlib import Path as P
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import splu
D=P('research/cuff-0730');O=P('test-results/v077-infra-tetra-0800');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
M=json.load(open(D/'manifest.json'))
import vtk
from vtk.util.numpy_support import vtk_to_numpy
p=P('/tmp/infra0800/FMA32547.stl');raw=p.read_bytes();assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()=='02dc631cc6312511db9824eee7f7667ec23f1f8c'
r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();U=vtk_to_numpy(r.GetOutput().GetPoints().GetData()).astype(float);V=np.c_[-(U[:,0]+14),1.70/.00555+U[:,2]-1341,U[:,1]+72+.08/.00555];FF=vtk_to_numpy(r.GetOutput().GetPolys().GetData()).reshape(-1,4)[:,1:].astype(int)
b=gzip.decompress((D/'infraspinatus-faces.u32.gz').read_bytes());assert H(b)==M['infraspinatus-faces.u32']['sha256'];F=np.frombuffer(b,'<u4').reshape(-1,3).astype(int);assert np.array_equal(F,FF) and len(V)==15842 and len(F)==31680
np.savez_compressed(O/'source.npz',positionsMm=V,faces=F)
# TetGen .poly ASCII source vertex order exact (17 significant digits).
def writepoly(p):
 with p.open('w')as f:
  print(len(V),3,0,0,file=f)
  for i,v in enumerate(V):print(i+1,*[format(x,'.17g')for x in v],file=f)
  print(len(F),0,file=f)
  for a in F:print('1 0',file=f);print('3',*(a+1),file=f)
  print(0,file=f);print(0,file=f)
def parse(p,n,typ):
 lines=[x.split('#')[0].split()for x in p.read_text().splitlines() if x.split('#')[0].split()]
 k=int(lines[0][0]);r=np.array([[typ(v)for v in x[:n+1]]for x in lines[1:1+k]]);return r
def grad(X,T):return np.stack([X[T[:,j]]-X[T[:,0]]for j in [1,2,3]],axis=2)
def det(X,T):return np.linalg.det(grad(X,T))
out=[]
for tag,flags in [('boundary','-pYQ'),('volume20','-pYa20Q')]:
 pf=O/f'{tag}.poly';writepoly(pf);t=time.monotonic()
 result=subprocess.run(['tetgen',flags,pf.name],cwd=O,capture_output=True,text=True,timeout=240);(O/f'{tag}-tetgen.log').write_text(result.stdout+'\n'+result.stderr);assert result.returncode==0,result.stderr
 n=parse(O/f'{tag}.1.node',3,float);e=parse(O/f'{tag}.1.ele',4,int);f=parse(O/f'{tag}.1.face',3,int)
 ids=n[:,0].astype(int);index={k:i for i,k in enumerate(ids.tolist())};W=n[:,1:];T=np.vectorize(index.__getitem__)(e[:,1:]);BF=np.vectorize(index.__getitem__)(f[:,1:])
 Bi=np.unique(BF); # .face output only external faces from Tetgen
 dd,idx=cKDTree(V).query(W[Bi]);assert dd.max()<1e-8 and len(Bi)==len(V) and len(set(idx.tolist()))==len(V)
 vmap={int(a):int(b)for a,b in zip(Bi,idx)};surface=np.sort(np.vectorize(vmap.__getitem__)(BF),axis=1);dest=np.sort(F,axis=1);assert {tuple(a)for a in surface}=={tuple(a)for a in dest}
 interior=np.setdiff1d(np.arange(len(W)),Bi);g0=grad(W,T);d0=np.linalg.det(g0);vol=abs(d0)/6;assert vol.min()>0
 Y=V[F];surfaceVol=np.einsum('ij,ij->i',Y[:,0],np.cross(Y[:,1],Y[:,2])).sum()/6;assert abs(vol.sum()/surfaceVol-1)<1e-8
 inv=np.linalg.inv(g0);g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr();solve=splu(K[interior][:,interior].tocsc())if len(interior)else None
 np.savez_compressed(O/f'{tag}-tets.npz',nodesMm=W,elements=T,tetBoundaryIndices=Bi,sourceBoundaryIndices=idx)
 row={'tag':tag,'flags':flags,'tetNodes':len(W),'tetra':len(T),'boundaryFaces':len(BF),'boundaryExact':True,'volumeRatio':float(vol.sum()/surfaceVol),'interior':len(interior),'maxMappingMm':float(dd.max()),'seconds':time.monotonic()-t,'rows':[]}
 for elev in [0,45,90,101]:
  fn=f'{elev}-infraspinatus-harmonic-dqs.f32';b=gzip.decompress((D/(fn+'.gz')).read_bytes());assert H(b)==M[fn]['sha256'];C=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/.00555
  X=W.copy();X[Bi]=C[idx]
  if len(interior):X[interior]=solve.solve(-K[interior][:,Bi]@X[Bi])
  jac=det(X,T)/d0;band=(jac<.95)|(jac>1.05)
  row['rows'].append({'elev':elev,'nonpositive':int((jac<=0).sum()),'min':float(jac.min()),'max':float(jac.max()),'bandOut':int(band.sum()),'bandOutVolumeFraction':float(vol[band].sum()/vol.sum()),'totalVolumeRatio':float((jac*vol).sum()/vol.sum())})
 out.append(row);print(json.dumps(row),flush=True);(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
