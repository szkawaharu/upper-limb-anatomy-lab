"""Mathematical necessary bound for same material point target,
including exact coincident source seams as zero-length graph edges.
Within the existing tested upper edge ratio (2), all fixed source owners
must be within twice each source path distance of target. A barycentric
surface material point obeys the weighted radius from a single pin.
Derive max feasible straight-line progress from prior valid static pose.
Does not assume stock field is clinical ground truth, or authorize pin changes."""
from pathlib import Path
import numpy as np,json,hashlib,time
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');S=.00555;N=lambda a:np.linalg.norm(a,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);assert H(L.tobytes())=='1d5b1a0147ed5c18ba65c52c246159f7c326a94a0e1f766b8c2d95926399a936';labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];idx=read('sourceIndex');pins=idx[read('pins')];owners=read('owners');sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));seams=[]
for k,ids in sup['coincidentSourceCoordinates'].items():seams.extend(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
seams=np.asarray(sorted(set(seams)),int);_,inv,cnt=np.unique(X[seams],axis=0,return_inverse=True,return_counts=True);links=[]
for i in np.flatnonzero(cnt>1):
 ids=seams[inv==i];links.extend((int(ids[0]),int(k)) for k in ids[1:])
links=np.array(links,int);assert len(links)==70 and np.array_equal(X[links[:,0]],X[links[:,1]])
q=np.load('../results/serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];C=q['classes'];raw=np.r_[L,B];p=Path('../../work0730/results/combined-serr-self0730.npz');assert H(p.read_bytes())=='181dc5569bbc5d92d1de0f8e63be54160210fa06e91f87f3506718ed2148df38';z=np.load(p);raw[z['index']]=z['position'];p=D/'localarap-risk-revert-40800.npz';assert H(p.read_bytes())=='e11253d16540794582ad4796a6ebcdc70c24bae61c07a7890eca9ff2f2c774f7';z=np.load(p);raw[z['index']]=z['position'];l=raw[:len(X)].astype(float)/S;b=raw[len(X):].astype(float)/S;assert np.array_equal(l[links[:,0]],l[links[:,1]])
witness=json.load(open(D/'source-witness0800.json'))['rows'];w=np.load(D/'visual-layer-witness0800.npz');quant=lambda a:np.quantile(a,[0,.1,.5,.9,.99,1]).tolist() if len(a) else []
def audit(k,X,F,Z,lab,pin,owner,links):
 m=np.load(D/f'{k}-stock-map0800.npz');ds=m['stockMotion'].astype(float);T=X+ds;zero=m['stockZero'];motion=N(Z-X)
 e=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);edge=N(X[e[:,1]]-X[e[:,0]]);a,b=np.r_[e,links].T;edge=np.r_[edge,np.zeros(len(links))];n=len(X);mat=coo_matrix((np.r_[edge,edge],(np.r_[a,b],np.r_[b,a])),shape=(n,n)).tocsr()
 # Collect surface witnesses with exact prior source barycentric weights (normalize tiny rounding).
 ww=[]
 for view in ['lateral','oblique']:
  rr=[r for r in witness if r['view']==view and r['muscle']==k and r['bone'] in ['R7','R8','R6']]
  f=np.array([r['nearestNativeFace']for r in rr]);a0=np.array([r['nearestNativeBary']for r in rr]);assert a0.min()>-1e-6;a0=np.maximum(a0,0);a0/=a0.sum(1)[:,None];ids=np.array([r['index']for r in rr]);V=F[f]
  ww.append(dict(view=view,face=V,bary=a0,target=w[view+'-stockPose'][ids]/S,source=np.einsum('ij,ijk->ik',a0,X[V]),base=np.einsum('ij,ijk->ik',a0,Z[V]),bound=np.zeros(len(rr)),pin=np.full(len(rr),-1,int),t=np.ones(len(rr))))
 margin=1e-5;bound=np.zeros(n);bp=np.full(n,-1,int);t=np.ones(n);tp=np.full(n,-1,int);baseViolation=0.
 def tmax(base,target,p,r):
  v=base-p;u=target-base;A=np.einsum('ij,ij->i',u,u);B=np.einsum('ij,ij->i',u,v);cc=np.einsum('ij,ij->i',v,v)-r*r;out=np.ones(len(A));mask=np.isfinite(r)&(A>1e-18)&(N(target-p)>r)
  # stable quadratic root (base must be feasible)
  out[mask]=np.clip((-B[mask]+np.sqrt(np.maximum(B[mask]**2-A[mask]*cc[mask],0)))/A[mask],0,1)
  return out
 start=time.monotonic()
 for p in pin:
  dd=dijkstra(mat,indices=int(p));radius=2*dd+margin;vv=N(T-Z[p])-radius;vb=N(Z-Z[p])-radius;baseViolation=max(baseViolation,float(vb.max()));larger=vv>bound;bound[larger]=vv[larger];bp[larger]=p
  a=tmax(Z,T,Z[p],radius);mask=a<t;t[mask]=a[mask];tp[mask]=p
  for q in ww:
   dd0=dd[q['face']];finite=np.isfinite(dd0).all(1);rad=np.full(len(dd0),np.inf);rad[finite]=2*np.einsum('ij,ij->i',q['bary'][finite],dd0[finite])+margin;vv=N(q['target']-Z[p])-rad;mask=vv>q['bound'];q['bound'][mask]=vv[mask];q['pin'][mask]=p;a=tmax(q['base'],q['target'],Z[p],rad);q['t']=np.minimum(q['t'],a)
 print(k,'paths',len(pin),'exact co-moving seam links',len(links),'seconds',time.monotonic()-start,flush=True)
 assert baseViolation==0
 # all fixed source pin positions exactly preserved for candidate target. t is a necessary bound, not sufficiency.
 t[pin]=0.;optimized=Z+t[:,None]*(T-Z);p0=np.zeros(n,bool);p0[pin]=True
 for j,p in enumerate(ww):p['pinOwner']=np.array([int(owner[np.where(pin==i)[0][0]])if i>=0 else -1 for i in p['pin']])
 rr=[]
 for i in np.unique(lab):
  m0=(lab==i)&zero&(motion>30)
  rr.append({'sheet':int(i),'zeroLargeMove':int(m0.sum()),'boundPositive':int((m0&(bound>0)).sum()),'boundGT30':int((m0&(bound>30)).sum()),'feasibleProgress':quant(t[m0]),'fullStraightLineAllowed':int((m0&(t>=.9999)).sum()),'atLeastHalf':int((m0&(t>=.5)).sum())})
 qrows=[]
 for p in ww:
  qrows.append({'view':p['view'],'witnesses':len(p['bound']),'directMaterialPointConflict':int((p['bound']>0).sum()),'conflictOver5Mm':int((p['bound']>5).sum()),'boundMm':quant(p['bound']),'pinOwners':{str(i):int((p['pinOwner']==i).sum())for i in np.unique(p['pinOwner'])},'straightLineProgress':quant(p['t']),'fullStraightLineAllowed':int((p['t']>=.9999).sum()),'atLeastHalf':int((p['t']>=.5).sum())})
 np.savez_compressed(O/f'{k}-pin-target-envelope0830.npz',bound=bound,boundPin=bp,tmax=t,tmaxPin=tp,target=optimized.astype('<f4'),**{q['view']+'-bound':q['bound']for q in ww},**{q['view']+'-pin':q['pin']for q in ww},**{q['view']+'-t':q['t']for q in ww})
 return {'muscle':k,'coMovingExactSeamLinks':len(links),'baseViolationMm':baseViolation,'sheetRows':rr,'sourceWitnessRows':qrows}
rr=[]
for args in [('v59Lat',X,F,l,labels,pins,owners,links),('v58Serratus',Y,G,b,np.zeros(len(Y),int),np.flatnonzero(C!=0),C[C!=0],np.empty((0,2),int))]:
 result=audit(*args);rr.append(result);print(json.dumps(result,indent=2),flush=True);(O/'pin-target-envelope0830.json').write_text(json.dumps({'scope':__doc__,'rows':rr,'releaseReady':False},indent=2))
