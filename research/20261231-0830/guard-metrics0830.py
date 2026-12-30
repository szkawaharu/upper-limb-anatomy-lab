from pathlib import Path
import numpy as np,json,hashlib,sys
O=Path('work0830/results');L=O/'lift';A=O/'raw';P=Path('/tmp/gh-composite-stock0830');k='v60DeltMid';tag=sys.argv[1];S=.00555;N=lambda a:np.linalg.norm(a,axis=-1)
X=np.fromfile(A/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;Q0=np.fromfile(L/f'{k}-groupLift.f32','<f4').reshape(-1,3);Y0=np.fromfile(O/'guard-final'/f'{tag}.f32','<f4').reshape(-1,3);Q=Q0.astype(float)/S;Y=Y0.astype(float)/S;F=np.fromfile(L/f'{k}-faces.u32','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);p=np.fromfile(A/f'{k}-parent.bin','<u4');w=np.fromfile(P/'reference'/f'{k}-weights.bin','<f4');pin=(w[p]==0)|(w[p]==1);assert np.array_equal(Y0[pin],Q0[pin])
def shape(V):
 return (N(V[E[:,1]]-V[E[:,0]])/N(X[E[:,1]]-X[E[:,0]]),N(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]))/N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]])))
def vol(V):
 t=V[F]-V[0];return float(np.sum(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])))/6)
a,b=shape(Q),shape(Y);result=[]
for k0,x,y in zip(['edge','area'],a,b):
 old=(x<.5)|(x>2);new=(y<.5)|(y>2);result.append({'kind':k0,'oldBad':int(old.sum()),'newBad':int(new.sum()),'newIDs':int((new&~old).sum()),'clearedIDs':int((old&~new).sum()),'worseRatioBeyond1e5':int(((y<np.minimum(.5,x)-1e-5)|(y>np.maximum(2,x)+1e-5)).sum())})
r={'tag':tag,'changedVertices':int((Y0!=Q0).any(1).sum()),'fixedOwnerCount':int(pin.sum()),'fixedOwnerBytesExact':True,'maxMoveMm':float(N(Y-Q).max()),'volumeRatioBaselineToRest':vol(Q)/vol(X),'volumeRatioCandidateToRest':vol(Y)/vol(X),'rows':result,'candidateSHA':hashlib.sha256(Y0.tobytes()).hexdigest(),'releaseReady':False}
print(r);(O/'guard-final'/f'{tag}-metrics.json').write_text(json.dumps(r,indent=2))
