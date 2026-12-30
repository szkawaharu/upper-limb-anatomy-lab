"""Independent numerical local Jacobian and return check of analytic
divergence-free artificial flow, including selected high-angle compact
curl composition. Volume determinant is analytic for exact ODE; RK4 point
samples and F32 surface remain separate, not actual joint-time continuum."""
from pathlib import Path
import json,numpy as np,hashlib
from scipy.spatial.transform import Rotation
from scipy.special import logsumexp
import vtk
from vtk.util.numpy_support import numpy_to_vtk,numpy_to_vtkIdTypeArray
D=Path('work0330');A=D/'payload';O=D/'results';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);F=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');N=lambda z:np.linalg.norm(z,axis=-1);P=X[C==2];B=X[C==1];c0=P.mean(0);b0=B.mean(0);freeC=X[C==0].mean(0)
sr=json.load(open(O/'volume-slab0330.json'));br=json.load(open(O/'fixed-slab0330.json'));actual=br['actualRig'];axis0=np.array(br['fixedAxis']);opt=json.load(open(O/'opt-slab0330.json'))['best'];rec=json.load(open(O/'local-curl-0.8-135.json'))
# Exact original closed source polygon; interior sample chosen by winding ray tool.
poly=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(X,deep=True));poly.SetPoints(pt);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));poly.SetPolys(cells)
rng=np.random.default_rng(20261231);q=rng.uniform(X.min(0),X.max(0),(12000,3));p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(q,deep=True));p.SetPoints(pts);sel=vtk.vtkSelectEnclosedPoints();sel.SetInputData(p);sel.SetSurfaceData(poly);sel.SetTolerance(1e-8);sel.Update();inside=np.array([sel.IsInside(i)for i in range(len(q))],bool);Q=q[inside][:800]
# Include source owner boundaries and source vertices, plus precise high-angle
# shape-repair source centers, to test the critical neighborhoods.
I=np.r_[rng.choice(np.flatnonzero(C==0),450,replace=False),rng.choice(np.flatnonzero(C==1),100,replace=False),rng.choice(np.flatnonzero(C==2),100,replace=False),np.array(rec['centers'],int)]
points=np.r_[Q,X[I]];print('sample points',len(points),'interior',len(Q),flush=True)
def kin(a):
 b=actual[str(a)]['clavicle'];rot=Rotation.from_quat(b['q']);c1=rot.apply(c0-np.array(b['rest'])/S)+np.array(b['p'])/S;omega=rot.as_rotvec();d=c1-c0;return c1,omega,d
def profile(z,e):
 t=np.clip(np.minimum(z,1-z)/e,0,1);k=1/(1-e);low=k*e*(t*t*t-.5*t*t*t*t);mid=k*(z-e/2);w=np.where(z<e,low,np.where(z>1-e,1-low,mid));dw=k*np.where((z<e)|(z>1-e),t*t*(3-2*t),1.);return w,dw
def slabparams(a,t,mode):
 c1,omega,d=kin(a);center=c0+t*d
 if mode=='curl':
  r=next(q for q in sr['rows']if q['angle']==a and q['axisMode']=='centers'and q['gauge']=='curl')
  return np.array(r['axis']),r['s0'],r['s1'],omega,d,center,center
 rt=Rotation.from_rotvec(t*omega);P1=rt.apply(P-c0)+center;axis=center-b0;axis/=N(axis);beta=opt['beta']if mode=='high'else 0;axis=(1-beta)*axis+beta*axis0;axis/=N(axis);s0=.15*logsumexp(B@axis/.15)+.25;s1=-.15*logsumexp(-P1@axis/.15)-.25;gamma=opt['gamma']if mode=='high'else .5;g=center+gamma*rt.apply(freeC-c0);return axis,s0,s1,omega,d,center,g
def vf(Y,p,mode):
 axis,s0,s1,omega,d,center,g=p;r=Y-center;rr=Y-g;z=np.clip((Y@axis-s0)/(s1-s0),0,1)
 if mode=='high':w,dw=profile(z,opt['epsilon']);dw/=s1-s0
 else:w=z*z*z*(10-15*z+6*z*z);dw=30*z*z*(1-z)*(1-z)/(s1-s0)
 rigid=d+np.cross(omega,r)
 if mode=='curl':
  A=.5*np.cross(d,r)-.5*np.sum(r*r,axis=1)[:,None]*omega;return w[:,None]*rigid+np.cross(dw[:,None]*axis,A)
 rt=rr-(rr@axis)[:,None]*axis;k=np.cross(axis,omega);b=float(axis@(d+np.cross(omega,g-center)));kr=rt@k;L=np.sum(rt*rt,axis=1);grad=b*.5*rt+(L[:,None]*k+2*kr[:,None]*rt)/8
 return w[:,None]*rigid-dw[:,None]*grad
def rk(X,steps,getp,vel,start=0,end=1):
 Z=X.copy();ts=np.linspace(start,end,2*steps+1);P=[getp(t)for t in ts];h=(end-start)/steps
 for i in range(steps):
  p0,p1,p2=P[2*i:2*i+3];a=vel(Z,p0);b=vel(Z+.5*h*a,p1);c=vel(Z+.5*h*b,p1);d=vel(Z+h*c,p2);Z+=h*(a+2*b+2*c+d)/6
 return Z
def baseflow(Z,a,mode,n,reverse=False):
 return rk(Z,n,lambda t:slabparams(a,t,mode),lambda z,p:vf(z,p,mode),1 if reverse else 0,0 if reverse else 1)
cent=np.array(rec['centerPositionsMm']);rad=np.array(rec['supportRadiiMm']);coe=[np.array(x['coefficients'])for x in rec['history']]
def curlv(z,coeff):
 v=np.zeros_like(z)
 for k,c in enumerate(cent):
  a=coeff[k]
  if N(a)<1e-14:continue
  r=z-c;L=N(r);inner=.15*rad[k];u=np.clip((L-inner)/(rad[k]-inner),0,1);w=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(rad[k]-inner);g=np.divide(r,L[:,None],out=np.zeros_like(r),where=L[:,None]>0)*dw[:,None];v+=w[:,None]*a+.5*(np.sum(g*r,1)[:,None]*a-r*(g@a)[:,None])
 return v
def localflow(z,n,reverse=False):
 for coeff in (coe[::-1] if reverse else coe):
  z=rk(z,n,lambda t:None,lambda y,p:curlv(y,coeff),1 if reverse else 0,0 if reverse else 1)
 return z
def full(Z,a,mode,n,reverse=False):
 if mode!='high':return baseflow(Z,a,mode,n,reverse)
 if reverse:return baseflow(localflow(Z,n,True),a,mode,n,True)
 return localflow(baseflow(Z,a,mode,n),n)
rows=[]
for a,mode in [(30,'curl'),(60,'curl'),(90,'dynamic'),(135,'high')]:
 x=full(points,a,mode,16);y=full(points,a,mode,32);back=full(y,a,mode,32,True);del0=N(y-x);ret=N(back-points)
 # central finite difference on material sample locations, analytic F64 mapping.
 J=[];h=.002
 for i in range(3):
  diff=np.zeros(3);diff[i]=h;J.append((full(points+diff,a,mode,32)-full(points-diff,a,mode,32))/(2*h))
 J=np.stack(J,axis=-1);det=np.linalg.det(J);sv=np.linalg.svd(J,compute_uv=False);row={'angle':a,'mode':mode,'samples':len(points),'interiorSamples':len(Q),'RK4_16vs32MaxMm':float(del0.max()),'return32MaxMm':float(ret.max()),'finiteDiffStepMm':h,'jacobianDetMin':float(det.min()),'jacobianDetMax':float(det.max()),'maxDetDeviation':float(np.abs(det-1).max()),'detOutside0.5to2':int(((det<.5)|(det>2)).sum()),'singularValueMin':float(sv.min()),'singularValueMax':float(sv.max())};rows.append(row);print(row,flush=True)
(O/'material-map0330.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
