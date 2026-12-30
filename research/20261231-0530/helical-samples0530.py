"""Independent dense barycentric determinant sample on every source face
whose conservative invariant-coordinate bounds intersect helical bumps. Four verified actual bone
poses, subdivisions n/8 (45 points per triangle). NOT continuous proof."""
from pathlib import Path
import numpy as np,json,sys,itertools,gzip
from scipy.spatial.transform import Rotation
O=Path('work0530/results');R=Path('/tmp/stock-trap-high0330/reference');old=Path('work0500/results');S=.00555;tag=sys.argv[1];d=json.load(open(O/(tag+'.json')));base=json.load(open(old/'chartbest0500.json'));sel=base['selected'];terms=np.array(sel['terms']);coef=np.array(sel['params']);ctr=np.array(base['sourceCenterMm']);scale=np.array(base['sourceScaleMm']);frame=d['coordinateFrame'];axis=np.array(frame['axis']);pitch=frame['pitchMm'];center=np.array(frame['centerMm']);ex=np.array(frame['ex']);ey=np.array(frame['ey']);plat=frame['plateauRad'];width=frame['widthRad'];centers=np.array(d['centersInvariantMm']);radii=np.array(d['radiiMm']);c0=np.array(d['coefs']);m=c0!=0;centers=centers[m];radii=radii[m];c0=c0[m]
keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower'];rig0=json.load(gzip.open('work0330/repo/research/20261231-0200/rig-stock0200-receipt.json.gz'))
n=int(sys.argv[2]);bary=np.array([q for q in itertools.product(range(n+1),repeat=3)if sum(q)==n])/n
def coords(P):
 q=P-center;z=q@axis;rv=q-z[:,None]*axis;rho=np.linalg.norm(rv,axis=1);angle=np.arctan2(rv@ey,rv@ex);rg=np.divide(rv,rho[:,None],out=np.zeros_like(rv),where=rho[:,None]>0);ag=np.divide(-np.sin(angle)[:,None]*ex+np.cos(angle)[:,None]*ey,rho[:,None],out=np.zeros_like(rv),where=rho[:,None]>0);hg=axis-pitch*ag
 v=np.clip((np.abs(angle)-plat)/(width-plat),0,1);psi=1-v**3*(10-15*v+6*v*v);dp=-30*v*v*(1-v)**2/(width-plat)*np.sign(angle);pg=dp[:,None]*ag
 return np.c_[rho,z-pitch*angle],rg,hg,psi,pg,angle
def eval(P):
 z=(P-ctr)/scale;pp=np.stack([z**i for i in range(4)],axis=2);A=np.ones((len(P),len(terms)))
 for j in range(3):A*=pp[:,j,terms[:,j]]
 raw=A@coef;G=np.zeros((len(P),3))
 for j in range(3):
  B=np.ones_like(A)
  for l in range(3):B*=pp[:,l,np.maximum(terms[:,l]-(l==j),0)]
  G[:,j]=(B@(coef*terms[:,j]))/scale[j]
 uv,rg,hg,psi,pg,theta=coords(P)
 for c,r,w in zip(centers,radii,c0):
  delta=uv-c;rr=np.sum(delta*delta,1)/r**2;ix=np.flatnonzero((rr<1)&(psi>0))
  if not len(ix):continue
  rho=np.sqrt(rr[ix]);f=1-rho;ph=f**4*(1+4*rho);raw[ix]+=w*ph*psi[ix];G[ix]+=w*(-20/r**2*f[:,None]**3*(delta[ix,0,None]*rg[ix]+delta[ix,1,None]*hg[ix])*psi[ix,None]+ph[:,None]*pg[ix])
 fac=((raw>0)&(raw<1)).astype(float)
 for a in (raw,1-raw):
  m=(a>0)&(a<.015);v=a[m]/.015;fac[m]=18*v*v-32*v**3+15*v**4
 return G*fac[:,None]
vels={}
for a in (30,60,90,135):
 b=next(q['bones']['scapula']for q in rig0['stockFrames']if q['angle']==a and q['yaw']==315);r0=np.array(b['rest'])/S;p=np.array(b['p'])/S;om=Rotation.from_quat(b['q']).as_rotvec();dd=p-r0;th=np.linalg.norm(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;V=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;vels[a]=(om,r0,np.linalg.solve(V,dd))
rows=[]
for k in keys:
 X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);T=X[F];mid=T.mean(1);h=np.linalg.norm(T-mid[:,None,:],axis=2).max(1);uv,rg,hg,psi,pg,theta=coords(mid);rhoMin=np.maximum(uv[:,0]-h,1e-8);angleDelta=np.minimum(np.pi,h/rhoMin);hr=h+abs(pitch)*angleDelta;mask=np.zeros(len(F),bool);bound=np.c_[h,hr]
 for c,r in zip(centers,radii):
  v=np.maximum(np.abs(uv-c)-bound,0);mask|=(np.sum(v*v,1)<r*r)&(np.abs(theta)<=width+angleDelta)
 ids=np.flatnonzero(mask);T=T[mask];samples={a:[]for a in vels}
 for i in range(0,len(T),120):
  P=np.einsum('bk,nkj->nbj',bary,T[i:i+120]).reshape(-1,3);G=eval(P)
  for a,(om,r0,vel)in vels.items():samples[a].append((1+np.sum(G*(np.cross(om,P-r0)+vel),1)).reshape(-1,len(bary)))
 for a in vels:
  Z=np.concatenate(samples[a])if samples[a]else np.empty((0,len(bary)));bad=(Z<.5)|(Z>2);row={'muscle':k,'angle':a,'affectedFaces':len(T),'sampleCount':Z.size,'range':[float(Z.min()),float(Z.max())]if Z.size else None,'badSamples':int(bad.sum()),'badParentIDs':ids[bad.any(1)].tolist()};rows.append(row);print(row,flush=True)
 (O/(tag+f'-sample{n}-0530.json')).write_text(json.dumps({'scope':__doc__,'tag':tag,'n':n,'rows':rows,'releaseReady':False},indent=2))
