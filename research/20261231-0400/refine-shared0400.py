"""Source-separated exact pair witnesses in shared four-muscle map:
subdivide only the witnessed parent triangles in source barycentric
coordinates, map with the identical common analytic field, and compare
exact actual subtriangle intersections. Diagnostic isolated refinement;
not a conforming replacement mesh or release certificate."""
from pathlib import Path
from fractions import Fraction as Q
import json,numpy as np,hashlib,sys
from scipy.spatial.transform import Rotation
D=Path('work0330');R=Path('/tmp/stock-trap0330/reference');O=Path('work0400/results');S=.00555;N=lambda a:np.linalg.norm(a,axis=-1);keys=['v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator'];xs=[];ws=[];fs=[];regions=[];beg=0
for k in keys:
 X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4');F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);xs.append(X);ws.append(w);fs.append(F);regions.append(slice(beg,beg+len(X)));beg+=len(X)
X=np.concatenate(xs);w=np.concatenate(ws);P=X[w==1];B=X[w==0];c0=P.mean(0);freeC=X[(w>0)&(w<1)].mean(0)
receipt=json.load(open(O/'shared-scap0400.json'));row=next(q for q in receipt['rows']if q['mode']=='fit'and q['angle']==30 and q['gamma']==.5);axis=np.array(row['axis']);l=row['lowerReserveMm'];h=row['upperReserveMm'];s0=float((B@axis).max()+l);b=json.load(open(D/'payload/trap-compare-manifest.json'))['rig']['30']['scapula'];rot=Rotation.from_quat(b['q']);om=rot.as_rotvec();c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;d=c1-c0
def base(Z,steps=24,reverse=False):
 def par(t):
  R=Rotation.from_rotvec(t*om);center=c0+t*d;pt=R.apply(P-c0)+center;s1=float((pt@axis).min()-h);g=center+.5*R.apply(freeC-c0);return center,s1,g
 def vel(Y,p):
  center,s1,g=p;r=Y-center;rr=Y-g;z=np.clip((Y@axis-s0)/(s1-s0),0,1);ww=z*z*z*(10-15*z+6*z*z);dw=30*z*z*(1-z)*(1-z)/(s1-s0);rtan=rr-(rr@axis)[:,None]*axis;k=np.cross(axis,om);bb=float(axis@(d+np.cross(om,g-center)));kr=rtan@k;L=np.sum(rtan*rtan,1);grad=bb*.5*rtan+(L[:,None]*k+2*kr[:,None]*rtan)/8
  return ww[:,None]*(d+np.cross(om,r))-dw[:,None]*grad
 return rk(Z,steps,par,vel,reverse)
def rk(Z,n,par,vel,rev=False):
 Y=Z.copy();ts=np.linspace(1,0,2*n+1)if rev else np.linspace(0,1,2*n+1);dt=(ts[-1]-ts[0])/n;params=[par(t)for t in ts]
 for i in range(n):
  p,q,r=params[2*i:2*i+3];k1=vel(Y,p);k2=vel(Y+.5*dt*k1,q);k3=vel(Y+.5*dt*k2,q);k4=vel(Y+dt*k3,r);Y+=dt*(k1+2*k2+2*k3+k4)/6
 return Y
rec=json.load(open(O/'shared-fit-0.5-local0.8-30.json'));cent=np.array(rec['centerMm']);rad=np.array(rec['supportRadiiMm']);co=[np.array(z['coefficients']).reshape(-1,3)for z in rec['history']]
def local(Z,steps=8,reverse=False,roundEach=False):
 Y=Z.copy()
 for coeff in (co[::-1]if reverse else co):
  def vel(V,p):
   out=np.zeros_like(V)
   for c,r,a in zip(cent,rad,coeff):
    if N(a)<1e-14:continue
    q=V-c;z=N(q);i=.15*r;u=np.clip((z-i)/(r-i),0,1);ww=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(r-i);g=np.divide(q,z[:,None],out=np.zeros_like(q),where=z[:,None]>0)*dw[:,None];out+=ww[:,None]*a+.5*(np.sum(g*q,1)[:,None]*a-q*(g@a)[:,None])
   return out
  Y=rk(Y,steps,lambda t:None,vel,reverse)
  if roundEach:Y=(Y*S).astype('<f4').astype(float)/S
 return Y
def full(Z,n=24,reverse=False):return base(local(Z,n,True),n,True)if reverse else local(base(Z,n),n)
v0=base(X,24);Y=local((v0*S).astype('<f4').astype(float)/S,8,roundEach=True);actual=np.concatenate([np.fromfile(O/f'{k}-shared-fit-0.5-local0.8-30.f32','<f4').reshape(-1,3)for k in keys]);pp=(Y*S).astype('<f4');print('replay',N(pp.astype(float)-actual.astype(float)).max()/S,np.sum(np.any(pp!=actual,axis=1)),flush=True)
src=(D/'repo/research/pec_three_exact_contact1230.py').read_text();exec(compile(src[src.index('def add('):src.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'))
r0=json.load(open(O/'exact-shared-fit-0.5-local0.8-30-all/receipt.json'));r1=json.load(open(O/'exact-shared-fit-0.5-local0.8-30-self/receipt.json'));pairs=[]
for r in r0['rows']+r1['rows']:
 if not all(k in keys for k in r['pair']):continue
 i,j=[keys.index(k)for k in r['pair']]
 for f,g,_ in r['newWitness']:pairs.append((i,j,f,g))
print('pairs',len(pairs),flush=True)
def grid(n):
 ids={};p=[]
 for i in range(n+1):
  for j in range(n+1-i):
   ids[(i,j)]=len(p);p.append([1-(i+j)/n,i/n,j/n])
 f=[]
 for i in range(n):
  for j in range(n-i):
   f.append([ids[(i,j)],ids[(i+1,j)],ids[(i,j+1)]])
   if i+j<n-1:f.append([ids[(i+1,j)],ids[(i+1,j+1)],ids[(i,j+1)]])
 return np.array(p),np.array(f)
def exact(z):return [tuple(Q.from_float(float(v))for v in t)for t in z]
out=[]
for n in (1,2,4,8,16):
 p,f=grid(n);faces=sorted(set((i,fi)for i,j,fi,fj in pairs)|set((j,fj)for i,j,fi,fj in pairs));coords=np.concatenate([p@xs[i][fs[i][fi]]for i,fi in faces]);# map common continuous points, then actual Float32 readback
 y=(full(coords,24)*S).astype('<f4');m={q:y[i*len(p):(i+1)*len(p)]for i,q in enumerate(faces)};count=0;rows=[]
 for i,j,fi,fj in pairs:
  u=m[(i,fi)];v=m[(j,fj)];T=u[f];U=v[f];lo=T.min(1);hi=T.max(1);l0=U.min(1);h0=U.max(1);cand=np.argwhere(((lo[:,None]<=h0[None])&(hi[:,None]>=l0[None])).all(2));ex=exact(u);ey=exact(v);hits=[]
  for ti,tj in cand:
   ty,_=classifyQ([ex[q]for q in f[ti]],[ey[q]for q in f[tj]])
   if ty!='separated':hits.append([int(ti),int(tj),ty])
  if hits:count+=1
  rows.append({'pair':[keys[i],keys[j],fi,fj],'hits':len(hits),'witnesses':hits})
 r={'divisions':n,'parentCount':len(pairs),'parentsStillIntersecting':count,'rows':rows};out.append(r);print('REFINE',n,count,flush=True);(O/'refine-shared0400.json').write_text(json.dumps({'scope':__doc__,'replayMaxMm':float(N(pp.astype(float)-actual.astype(float)).max()/S),'results':out,'releaseReady':False},indent=2))
