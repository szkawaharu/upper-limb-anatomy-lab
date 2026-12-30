"""Alternative necessary source-target envelope at fixed owner points.
Instead of restricting each point to the straight line toward old stock
pose, project to the intersection of all source shortest-path radius
balls. This is only a necessary edge-length feasibility set, not proof of
a full valid deformation or clinical stock position."""
from pathlib import Path
import numpy as np,hashlib,json,time
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');OUT=Path('../../work1000/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def rd(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);q=np.load('../results/serratus-native-repaired-870700.npz');orig=np.r_[L,q['positionsF32']];p=np.load(D/'localarap-risk-revert-40800.npz');raw=orig.copy();raw[p['index']]=p['position'];Y=raw[:len(L)].astype(float)/S;lab=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];I=np.flatnonzero(lab==7);pin=rd('sourceIndex')[rd('pins')];owners=rd('owners');sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));seam=[]
for k,ids in sup['coincidentSourceCoordinates'].items():seam.extend(np.flatnonzero(lab==int(k))[np.array(ids,int)].tolist())
seam=np.array(sorted(set(seam)),int);_,inv,cnt=np.unique(X[seam],axis=0,return_inverse=True,return_counts=True);links=[]
for i in np.flatnonzero(cnt>1):
 j=seam[inv==i];links.extend((int(j[0]),int(k))for k in j[1:])
links=np.array(links,int);assert len(links)==70 and np.array_equal(X[links[:,0]],X[links[:,1]]) and np.array_equal(Y[links[:,0]],Y[links[:,1]])
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);a,b=np.r_[E,links].T;le=np.r_[le,np.zeros(len(links))];mat=coo_matrix((np.r_[le,le],(np.r_[a,b],np.r_[b,a])),shape=(len(X),len(X))).tocsr()
z=np.load(D/'v59Lat-stock-map0800.npz');T=X[I]+z['stockMotion'][I];base=Y[I];env=np.load(O/'v59Lat-pin-target-envelope0830.npz');line=env['target'][I].astype(float);m0=z['stockZero'][I]&(N(base-X[I])>30);large=N(T-base)>20

# Counterfactual necessary condition only: keep full actual model intact.
# Compare owner balls from 38 ambiguous surface-contact points to all
# remaining trunk and humeral supports. No candidate geometry modified.
n=len(I);P0=Y[pin];worstAll=np.full(n,-np.inf);worstKnown=np.full(n,-np.inf);worstScap=np.full(n,-np.inf);arg=np.zeros(n,int)
st=time.monotonic()
for j,p in enumerate(pin):
 d=dijkstra(mat,indices=int(p))[I];r=2*d+1e-5;vv=N(T-P0[j])-r;sel=vv>worstAll;arg[sel]=j;worstAll=np.maximum(worstAll,vv)
 if owners[j]==1:worstScap=np.maximum(worstScap,vv)
 else:worstKnown=np.maximum(worstKnown,vv)
 if j%150==0:print('paths',j,time.monotonic()-st,flush=True)
regions=[]
for label,mask in [('all',np.ones(n,bool)),('stockZeroLargeMove',m0),('oldTargetMovesOver20',large)]:
 full=mask&(worstAll>0);known=mask&(worstKnown>0);scap=mask&(worstScap>0);regions.append({'region':label,'vertices':int(mask.sum()),'allOwnerInfeasible':int(full.sum()),'remainingOwnerInfeasibleCounterfactual':int(known.sum()),'scapulaInequalityOnly':int((full&~known).sum()),'scapulaMostRestrictive':int((full&(owners[arg]==1)).sum()),'allMaxLowerBoundResidualMm':float(np.maximum(worstAll[mask],0).max()),'remainingMaxLowerBoundResidualMm':float(np.maximum(worstKnown[mask],0).max()),'allMeanLowerBoundResidualMm':float(np.maximum(worstAll[mask],0).mean()),'remainingMeanLowerBoundResidualMm':float(np.maximum(worstKnown[mask],0).mean())})
print(json.dumps(regions,indent=2),flush=True)
r={'scope':'Counterfactual necessary fixed-point metric bound ONLY. Current 38 scapular model supports retained unchanged. No evidence of this atlas subject’s histological attachment, and no clinical or release inference.','pins':len(pin),'scapulaModelPoints':int((owners==1).sum()),'trunkHumeralPins':int((owners!=1).sum()),'seamLinks':len(links),'regions':regions,'releaseReady':False}
(OUT/'scapular-counterfactual-envelope1000.json').write_text(json.dumps(r,indent=2))
