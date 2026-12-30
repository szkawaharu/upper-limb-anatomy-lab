"""Alternative necessary source-target envelope at fixed owner points.
Instead of restricting each point to the straight line toward old stock
pose, project to the intersection of all source shortest-path radius
balls. This is only a necessary edge-length feasibility set, not proof of
a full valid deformation or clinical stock position."""
from pathlib import Path
import numpy as np,hashlib,json,time
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');OUT=Path('../../work0900/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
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
n=len(I);npin=len(pin);rad=np.memmap(OUT/'pin-geodesic-7-0900.f64',mode='w+',dtype='float64',shape=(npin,n));P0=Y[pin]
st=time.monotonic();topVal=np.full((n,6),-np.inf);topId=np.zeros((n,6),int);baseMax=0.;lineMax=0.
for j,p in enumerate(pin):
 d=dijkstra(mat,indices=int(p))[I];r=2*d+1e-5;rad[j]=r;baseMax=max(baseMax,float((N(base-P0[j])-r).max()));lineMax=max(lineMax,float((N(line-P0[j])-r).max()))
 val=N(T-P0[j])-r;low=np.argmin(topVal,axis=1);ix=np.flatnonzero(val>topVal[np.arange(n),low]);topVal[ix,low[ix]]=val[ix];topId[ix,low[ix]]=j
rad.flush();print('paths',npin,n,'seconds',time.monotonic()-st,'baseMax',baseMax,'lineMax',lineMax,flush=True)
assert baseMax<1e-7
# select active constraints only where direct target is incompatible. Others
# are left unchanged initially; all owner balls are verified afterwards.
active=topVal.max(1)>0;u=np.flatnonzero(active);target=T.copy();row=np.arange(len(u));slots=topId[u].copy();slots=np.concatenate([slots,np.full((len(u),1),-1,int)],1)
# include prior most restrictive straight-line pin, where present.
pp=env['tmaxPin'][I[u]];mp={int(k):j for j,k in enumerate(pin)};slots[:,-1]=np.array([mp.get(int(k),-1)for k in pp])
for cycle in range(5):
 p=T[u].copy();dual=np.zeros((len(u),slots.shape[1],3));actual=np.maximum(slots,0);center=P0[actual];radius=rad[actual,I[0]*0+u[:,None]];radius=np.where(slots>=0,radius,np.inf)
 for it in range(150):
  old=p.copy()
  for k in range(slots.shape[1]):
   c=center[:,k];r=radius[:,k];q=p+dual[:,k];d=q-c;v=c+d*np.minimum(1,r/np.maximum(N(d),1e-30))[:,None];dual[:,k]=q-v;p=v
  if it%20==0 and N(p-old).max()<1e-7:break
 target[u]=p
 # Check every original pin, not selected ones only; add most violated ball.
 worst=np.full(n,-np.inf);which=np.full(n,-1,int)
 for j,p0 in enumerate(P0):
  r=rad[j];v=N(target-p0)-r;sel=v>worst;worst[sel]=v[sel];which[sel]=j
 print('cycle',cycle,'active',len(u),'violations',int((worst>1e-5).sum()),'max',float(worst.max()),'time',time.monotonic()-st,flush=True)
 if not (worst>1e-5).any():break
 # Add genuinely new violations to same active set. A direct feasible
 # stock target never needs a correction, so all violating vertices in u.
 assert np.setdiff1d(np.flatnonzero(worst>1e-5),u).size==0
 new=which[u];new[np.any(slots==new[:,None],1)]=-1;slots=np.c_[slots,new]
# Guarantee final numerical all-ball feasibility using maximal straight
# progress from known feasible prior pose toward the projected result.
t=np.ones(n);d=target-base;AA=np.einsum('ij,ij->i',d,d)
for j,p0 in enumerate(P0):
 r=rad[j];v=base-p0;mask=np.isfinite(r)&(AA>1e-20)&(N(target-p0)>r)
 if mask.any():
  b=np.einsum('ij,ij->i',v[mask],d[mask]);c=np.einsum('ij,ij->i',v[mask],v[mask])-r[mask]**2;root=(-b+np.sqrt(np.maximum(b*b-AA[mask]*c,0)))/AA[mask];t[mask]=np.minimum(t[mask],np.clip(root,0,1))
target=base+t[:,None]*d;maxV=-np.inf
for j,p0 in enumerate(P0):maxV=max(maxV,float((N(target-p0)-rad[j]).max()))
assert maxV<1e-6
# Owner pins remain exact target points.
pinsLocal=np.isin(I,pin);target[pinsLocal]=base[pinsLocal]
# A *single common* target for same-coincident seams is not guaranteed by
# per-vertex feasibility. Do not apply target at existing fixed seam.
si=np.isin(I,seam);target[si]=base[si]
quant=lambda a:np.quantile(a,[0,.1,.5,.9,.99,1]).tolist()
d0=N(line-T);d1=N(target-T);rows=[]
for label,mask in [('all',np.ones(n,bool)),('stockZeroLargeMove',m0),('targetInfeasible',active),('infeasibleLargeMove',active&m0)]:
 rows.append({'region':label,'vertices':int(mask.sum()),'lineResidualMm':quant(d0[mask]),'projectedResidualMm':quant(d1[mask]),'meanResidualLine':float(d0[mask].mean()),'meanResidualProjected':float(d1[mask].mean()),'improvedVerticesGT0.1':int((mask&(d0-d1>.1)).sum()),'worsenedVerticesGT0.1':int((mask&(d1-d0>.1)).sum()),'maxImprovementMm':float((d0-d1)[mask].max())})
new=env['target'].astype(float).copy();new[I]=target;np.savez_compressed(OUT/'nearest-pin-target-lat70900.npz',target=new.astype('<f4'),partIndices=I,projectedTarget=target,straightLineTarget=line,sourceTarget=T,projectionProgress=t)
report={'scope':__doc__,'pinPaths':npin,'seamLinks':len(links),'baseMaxViolationMm':baseMax,'lineMaxViolationMm':lineMax,'projectedMaxViolationMm':maxV,'cycles':cycle+1,'rows':rows,'releaseReady':False};(OUT/'nearest-pin-envelope0900.json').write_text(json.dumps(report,indent=2));print(json.dumps(report,indent=2))
