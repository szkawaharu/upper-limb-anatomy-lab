"""Necessary (not sufficient) shape feasibility of source-material target.
For each fixed vertex p, any deformation respecting upper edge ratio 2 has
||z_i-z_p|| <= 2 * shortest rest-graph path(p,i). Therefore target distance
outside this ball is a rigorous necessary lower bound on residual motion.
Exact source pins kept, previous frozen seams evaluated separately, not
designated as anatomical pins. Float64 conservative 1e-5mm margin."""
from pathlib import Path
import numpy as np,json,hashlib,time
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');S=.00555;N=lambda a:np.linalg.norm(a,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);assert H(L.tobytes())=='1d5b1a0147ed5c18ba65c52c246159f7c326a94a0e1f766b8c2d95926399a936';labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];idx=read('sourceIndex');pins=idx[read('pins')];owners=read('owners');sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));seams=[]
for k,ids in sup['coincidentSourceCoordinates'].items():seams.extend(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
seams=np.asarray(sorted(set(seams)-set(pins.tolist())),int)
q=np.load('../results/serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];C=q['classes'];raw=np.r_[L,B];p=Path('../../work0730/results/combined-serr-self0730.npz');assert H(p.read_bytes())=='181dc5569bbc5d92d1de0f8e63be54160210fa06e91f87f3506718ed2148df38';z=np.load(p);raw[z['index']]=z['position'];z=np.load(D/'localarap-risk-revert-40800.npz');raw[z['index']]=z['position'];l=raw[:len(X)].astype(float)/S;b=raw[len(X):].astype(float)/S
witness=json.load(open(D/'source-witness0800.json'))['rows']
quant=lambda a:np.quantile(a,[0,.1,.5,.9,.99,1]).tolist() if len(a) else []
def audit(k,X,F,Z,lab,pin,owner,seam):
 m=np.load(D/f'{k}-stock-map0800.npz');w=m['stockWeight'];ds=m['stockMotion'].astype(float);T=X+ds;zero=m['stockZero'];motion=N(Z-X);err=N(Z-T)
 e=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);dist=N(X[e[:,1]]-X[e[:,0]]);a,b=e.T;n=len(X);mat=coo_matrix((np.r_[dist,dist],(np.r_[a,b],np.r_[b,a])),shape=(n,n)).tocsr()
 # independently check accepted baseline satisfies each upper-bound path
 bound=np.zeros(n);bp=np.full(n,-1,int);baseViolation=0.;seamBound=np.zeros(n);bsp=np.full(n,-1,int)
 start=time.monotonic()
 for ids,B,I in [(pin,bound,bp),(seam,seamBound,bsp)]:
  for p in ids:
   dd=dijkstra(mat,indices=int(p));mask=np.isfinite(dd); vv=N(T-Z[p])-2*dd-1e-5;vb=N(Z-Z[p])-2*dd-1e-5;baseViolation=max(baseViolation,float(vb.max()));larger=vv>B;B[larger]=vv[larger];I[larger]=p
 print(k,'paths',len(pin),len(seam),'seconds',time.monotonic()-start,flush=True)
 rows=[];rpin=[]
 for i in np.unique(owner):
  sel=pin[owner==i];rpin.append({'owner':int(i),'count':len(sel),'zeroStock':int(zero[sel].sum()),'nativeDisplacementMm':quant(motion[sel]),'targetErrorMm':quant(err[sel]),'stockWeight':quant(w[sel])})
 for i in np.unique(lab):
  z0=(lab==i)&zero;z1=z0&(motion>30)
  rows.append({'sheet':int(i),'vertices':int((lab==i).sum()),'stockZero':int(z0.sum()),'stockZeroNativeMoveGT30':int(z1.sum()),'ownerPinInfeasibleZero':int((z0&(bound>0)).sum()),'ownerPinInfeasibleGT5':int((z0&(bound>5)).sum()),'ownerPinInfeasibleGT30':int((z0&(bound>30)).sum()),'zeroMoveGT30PinInfeasible':int((z1&(bound>0)).sum()),'zeroMoveGT30PinBoundMm':quant(bound[z1]),'sameFrozenSeamBoundMm':quant(np.maximum(bound,seamBound)[z1])})
 wr=[]
 for view in ['lateral','oblique']:
  rr=[r for r in witness if r['view']==view and r['muscle']==k and r['bone'] in ['R7','R8','R6']]
  f=np.array([r['nearestNativeFace']for r in rr]);a0=np.array([r['nearestNativeBary']for r in rr]);V=F[f];nn=np.einsum('ij,ij->i',a0,motion[V]); # interpolation of distance lower bounds is not rigorous; use per-face all-three vertex counts, separate
  vv=bound[V];ss=np.maximum(bound,seamBound)[V]
  wr.append({'view':view,'witnesses':len(rr),'all3PinConflict':int((vv.min(1)>0).sum()),'anyPinConflict':int((vv.max(1)>0).sum()),'all3PinOrFrozenSeamConflict':int((ss.min(1)>0).sum()),'all3PinConflictGT5':int((vv.min(1)>5).sum()),'maxVertexPinBound':quant(vv.max(1)),'maxVertexWithFrozenSeamBound':quant(ss.max(1))})
 np.savez_compressed(O/f'{k}-pin-geodesic0830.npz',bound=bound,pinIndex=bp,seamBound=seamBound,seamIndex=bsp)
 return {'muscle':k,'baseUpperBoundViolationMm':baseViolation,'ownerPins':rpin,'sheetRows':rows,'sourceWitnessRows':wr,'maxOwnerBoundMm':float(bound.max()),'maxFrozenSeamBoundMm':float(seamBound.max())}
rr=[]
for args in [('v59Lat',X,F,l,labels,pins,owners,seams),('v58Serratus',Y,G,b,np.zeros(len(Y),int),np.flatnonzero(C!=0),C[C!=0],np.empty(0,int))]:
 result=audit(*args);rr.append(result);print(json.dumps(result,indent=2),flush=True);(O/'pin-geodesic0830.json').write_text(json.dumps({'scope':__doc__,'rows':rr,'releaseReady':False},indent=2))
