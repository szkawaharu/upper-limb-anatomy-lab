"""Rebuild exact derived source-rest point deltas and independently check conforming tetrahedralization. No product or anatomical validation claim."""
from pathlib import Path
import json,hashlib,subprocess,time
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
R=Path('research');O=Path('test-results/v077-pec-stern-constrained-tets1130');O.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
def q(v):
 return [float(x)for x in np.quantile(v,[0,.01,.05,.5,.95,.99,1])]if len(v)else []
def weighted_quant(values,weight,qs=(0,.01,.05,.5,.95,.99,1)):
 i=np.argsort(values);x=values[i];w=weight[i];c=np.cumsum(w)/w.sum()
 return [float(x[np.minimum(len(x)-1,np.searchsorted(c,t,side='left'))]) for t in qs]
def volume(V,F):
 P=V-V.mean(0);return float(np.einsum('ij,ij->i',P[F[:,0]],np.cross(P[F[:,1]],P[F[:,2]])).sum()/6)
def vertices_components(V,F):
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);S=coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(len(V),len(V))).tocsr();n,L=connected_components(S,directed=False)
 assert (L[F]==L[F[:,0],None]).all()
 sz=np.bincount(L);k=int(np.argmax(sz));idx=np.flatnonzero(L==k);vm=np.full(len(V),-1,int);vm[idx]=np.arange(len(idx));G=vm[F[L[F[:,0]]==k]]
 return idx,G,n,sorted(sz.tolist(),reverse=True)
def write_poly(path,V,F):
 with path.open('w')as f:
  f.write(f'{len(V)} 3 0 0\n')
  for j,v in enumerate(V,1):f.write(f'{j} {v[0]:.17g} {v[1]:.17g} {v[2]:.17g}\n')
  f.write(f'{len(F)} 0\n')
  for t in F+1:f.write(f'1 0\n3 {t[0]} {t[1]} {t[2]}\n')
  f.write('0\n0\n')
def read_table(p,cols):
 rows=[]
 for l in p.read_text().splitlines():
  a=l.split('#')[0].split()
  if a:rows.append(a)
 n=int(rows[0][0]);assert len(rows)==n+1
 vals=np.array([[float(v)for v in a[:cols]]for a in rows[1:]],float)
 return vals
def det(V,T):
 E=np.stack([V[T[:,i]]-V[T[:,0]]for i in [1,2,3]],axis=2);return np.linalg.det(E),E
def check_mesh(V,F,tetdir,stem,options):
 seeds=np.empty((0,3),float)
 poly=tetdir/f'{stem}.poly';write_poly(poly,np.vstack([V,seeds]),F);start=time.time()
 try:
  run=subprocess.run(['tetgen',options,poly.name],cwd=tetdir,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=110)
  log=run.stdout
 except subprocess.TimeoutExpired as e:
  return {'success':False,'reason':'tetgen timeout','seconds':time.time()-start},None
 (tetdir/f'{stem}-tetgen.log').write_text(log)
 if run.returncode or not (tetdir/f'{stem}.1.node').is_file():
  return {'success':False,'reason':'tetgen did not produce a conforming mesh','code':run.returncode,'tail':log[-4000:],'seconds':time.time()-start},None
 nd=read_table(tetdir/f'{stem}.1.node',4);el=read_table(tetdir/f'{stem}.1.ele',5);W=nd[:,1:];ids=nd[:,0].astype(int);idx={int(x):i for i,x in enumerate(ids)};T=np.array([[idx[int(v)]for v in row[1:]]for row in el],int)
 distances,src2tet=cKDTree(W).query(V);maxerr=float(distances.max());bijective=len(np.unique(src2tet))==len(V)
 faces=np.sort(T[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);U,C=np.unique(faces,axis=0,return_counts=True);boundary=U[C==1];expected=np.sort(src2tet[F],axis=1);key=lambda a:a[np.lexsort(a.T[::-1])]
 exact_boundary=boundary.shape==expected.shape and np.array_equal(key(boundary),key(expected))
 de,E=det(W,T);absvol=abs(de)/6;sv=volume(V,F);ratio=float(absvol.sum()/abs(sv));cond=np.linalg.cond(E)
 seedErr,seedIdx=cKDTree(W).query(seeds);seedPreserved=bool(len(np.unique(seedIdx))==len(seeds) and (len(seeds)==0 or seedErr.max()<=1e-7) and not np.intersect1d(seedIdx,src2tet).size)
 valid=seedPreserved and bijective and maxerr<=1e-7 and exact_boundary and C.max()<=2 and (absvol>1e-12).all() and abs(ratio-1)<1e-6
 result={'success':bool(valid),'returnCode':run.returncode,'seedCount':len(seeds),'seedPreserved':seedPreserved,'seedMaxErrorMm':float(seedErr.max()) if len(seeds) else 0.0,'tetNodes':len(W),'tetCount':len(T),'interiorNodes':int(len(W)-len(src2tet)),'boundaryFaces':len(boundary),'expectedFaces':len(F),'boundaryExact':bool(exact_boundary),'sourcePointBijection':bool(bijective),'maxBoundaryMappingMm':maxerr,'tetVolumeMm3':float(absvol.sum()),'surfaceSignedVolumeMm3':sv,'volumeRatio':ratio,'tetVolumeQuantileMm3':q(absvol),'elementConditionQuantile':q(cond),'conditionAbove1e4':int((cond>1e4).sum()),'seconds':time.time()-start}
 if not valid:return result,None
 return result,(W,T,src2tet,de,E,absvol)

delta=json.loads((R/'v077-20261229-1130-stern-rest-delta.json').read_text())
res={}
for k,x in delta.items():
 src=list(Path('recovery-pec-rest1100').rglob(k+'/source-raw-and-lift.npz'));assert len(src)==1,src
 assert H(src[0].read_bytes())==x['sourceFileSha'];q0=np.load(src[0]);V=q0['positionsMm'].copy();F=q0['faces'];pin=q0['rawFixed0']|q0['rawFixed1']
 assert H(V.tobytes())==x['originalArraySha'] and H(F.tobytes())==x['facesSha'] and H(pin.tobytes())==x['pinSha']
 old=V.copy()
 for c in x['changes']:
  i=c['index'];assert not pin[i] and np.array_equal(V[i],c['before']);V[i]=c['after']
 assert H(V.tobytes())==x['candidateArraySha'] and np.array_equal(V[pin],old[pin])
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);S=coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(len(V),len(V))).tocsr();n,L=connected_components(S,directed=False);I=np.flatnonzero(L==0);M=np.full(len(V),-1,int);M[I]=np.arange(len(I));G=M[F[L[F[:,0]]==0]]
 assert H(I.tobytes())==x['majorIndicesSha'] and H(G.tobytes())==x['majorFacesSha']
 D=O/k;D.mkdir(exist_ok=True);report={'sourceExact':True,'pinsUnchanged':True,'sourceDeltaMaxMm':float(np.linalg.norm(V-old,axis=1).max()),'options':[]}
 for opt,stem in [('-pYQ','plain'),('-pYq1.4Q','quality')]:
  rr,dat=check_mesh(V[I],G,D,stem,opt);rr['options']=opt;print(k,json.dumps(rr),flush=True);report['options'].append(rr)
  if dat:
   W,T,B,de,_,vol=dat;flip=de<0;T[flip]=T[flip][:,[1,0,2,3]];de2,_=det(W,T);assert np.all(de2>0)
   np.savez_compressed(D/(stem+'-exact-tets.npz'),nodesMm=W,elements=T,boundaryIndices=B,rawMajorIndices=I,restVolume=de2/6,majorFixed=pin[I]);rr['meshSha']=H((D/(stem+'-exact-tets.npz')).read_bytes())
 res[k]=report;(O/'receipt.json').write_text(json.dumps(res,indent=2))
