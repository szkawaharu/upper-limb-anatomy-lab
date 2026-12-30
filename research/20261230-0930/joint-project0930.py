"""Contact halfspace projection of joint native field, exact owner/seams fixed.
The contact rows preserve chosen prior triangle separation planes *relative*
across both moving sides. This is only a finite linear constraint set; full
exact triangle/bone audits and continuous tests remain independent."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,ctypes as CT
from scipy.optimize import minimize,LinearConstraint
P0=Path('../../work0900/results/material-admm0900.py')
exec(P0.read_text().split('def solve_part(')[0])
OLD=Path('../../work0900/results');OUT=Path('../../work0930/results')
q=np.load(OLD/'material-pixel-guard-7-4-0900.npz');raw=orig.copy();raw[q['index']]=q['position'];cur=raw.astype(float)/S
z=np.load(OUT/'joint-constraints0930.npz');assert H(raw.tobytes())==str(z['priorSHA']);pin=fix.copy();pin[z['hold']]=True
ix=z['index'].copy();cf=z['coef'].copy();norm=z['normal'].copy();bound=z['bound'].copy();valid=(ix>=0)&~pin[np.maximum(ix,0)];ix[~valid]=-1;cf[~valid]=0
ok=valid.any(1);ix=np.ascontiguousarray(ix[ok],dtype=np.int32);cf=np.ascontiguousarray(cf[ok]);norm=np.ascontiguousarray(norm[ok]);bound=np.ascontiguousarray(bound[ok]);n=len(cur)
lib=CT.CDLL(str((OUT/'joint-row-project0930.so').resolve()));fn=lib.project;fp=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS');ip=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS');fn.argtypes=[fp,ip,fp,fp,fp,fp,CT.c_int,fp,CT.c_int,CT.c_double,fp];fn.restype=CT.c_int
# Independently compare on known small random convex halfspace systems.
rng=np.random.default_rng(930);err=[]
for a in range(30):
 m=8;N0=5;idx=np.full((m,4),-1,np.int32);cc=np.zeros((m,4));nn=rng.normal(size=(m,3));nn/=N(nn)[:,None];b=-rng.uniform(.02,1,m);Wt=rng.uniform(.3,3,N0);A=np.zeros((m,3*N0))
 for j in range(m):
  ind=rng.choice(N0,2,replace=False);idx[j,:2]=ind;cc[j,:2]=[1,-1]
  for k,c in zip(ind,cc[j,:2]):A[j,3*k:3*k+3]=c*nn[j]
 d0=rng.normal(size=(N0,3));d=d0.copy();u=np.zeros(m);res=np.zeros(3);fn(d,idx,cc,nn,b,1/Wt,m,u,4000,1e-10,res)
 w=np.repeat(Wt,3);target=d0.ravel();opt=minimize(lambda x:.5*np.sum(w*(x-target)**2),np.zeros(3*N0),jac=lambda x:w*(x-target),constraints=[LinearConstraint(A,b,np.inf)],method='SLSQP',options={'ftol':1e-12,'maxiter':1000})
 assert opt.success and res[0]<1e-8
 err.append(float(N(d-opt.x.reshape(-1,3)).max()))
print('independent projection random QP max error',max(err),flush=True);assert max(err)<2e-5
Q,ar=basis(rest,Ffull);mass=np.maximum(np.bincount(Ffull.ravel(),weights=np.repeat(ar/3,3),minlength=n),.01);inv=np.ascontiguousarray(1/np.clip(mass,.1,20))
def residual(d):
 v=np.einsum('rkd,rkd->r',d[np.maximum(ix,0)],cf[:,:,None]*norm[:,None,:]);return np.maximum(bound-v,0.)
rows=[]
for name in sys.argv[1:]:
 p=OUT/name;q=np.load(p);v=orig.copy();v[q['index']]=q['position'];d=v.astype(float)/S-cur;d[pin]=0
 pre=d.copy();u=np.zeros(len(ix));res=np.zeros(3);start=time.monotonic()
 for rounds in [100,500,1500]:
  it=fn(d,ix,cf,norm,bound,inv,len(ix),u,rounds,1e-9,res);assert np.array_equal(d[pin],np.zeros_like(d[pin]));rr=residual(d);print('projection',name,rounds,it,res.tolist(),rr.max(),float(N(d-pre).max()),time.monotonic()-start,flush=True)
  if res[0]<1e-9:break
 vf=((cur+d)*S).astype('<f4');vf[fix]=raw[fix];assert np.array_equal(vf[fix],raw[fix]);r1=residual(vf.astype(float)/S-cur);j=np.flatnonzero(np.any(vf!=orig,1));p0=OUT/('projected-'+name);np.savez_compressed(p0,index=j.astype('<u4'),position=vf[j],latCount=nlat)
 r={'file':name,'priorResidualMaxMm':float(residual(pre).max()),'afterDoubleResidualMaxMm':float(res[0]),'afterF32ResidualMaxMm':float(r1.max()),'afterResidualGT001':int((r1>.001).sum()),'maxRepairMm':float(N(d-pre).max()),'maxIncrementMm':float(N(d).max()),'seconds':time.monotonic()-start,'out':p0.name,'sha':H(p0.read_bytes())};print(json.dumps(r),flush=True);rows.append(r)
(OUT/'joint-row-project0930.json').write_text(json.dumps({'scope':'Relative row projection only, exact source owners fixed; F32 and independent actual geometry audits needed.','randomQPSamples':len(err),'maxIndependentErrorMm':max(err),'rows':rows,'releaseReady':False},indent=2))
