"""Independent numerical central-difference check of closed signed depth
nearest-face barycentric directional derivative, across actual split
geometry inputs. Linear displacement is diagnostic only, no actual
joint motion/shape/clearance claim."""
from pathlib import Path
import numpy as np,sys,json,importlib.util
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
O=Path('../grid1300');L=Path('../grid1200');D=Path('../grid1330');mode=sys.argv[1];N=[len(np.fromfile('/tmp/native-lat-field0200/sourceFloat32.bin','<f4'))//3,len(np.fromfile(O/'serratus/canonicalSourceMm.bin','<f8'))//3];roots=[L,O];names=[mode,'serratus'];K=[f'commoncoarsecover-{mode}-h12-p000-w5','serratus-canonical-chart-h12'];J=[f'symdepth-native-serratus-{mode}-h12-lat',f'symdepth-native-serratus-{mode}-h12-serratus'];F=[];V=[];delta=[]
for i in range(2):
 p=roots[i]/(K[i]+'-part');q=roots[i]/(J[i]+'-part');nm=names[i];F.append(np.fromfile(p/f'{nm}-faces.bin','<u4').reshape(-1,3));a=np.fromfile(p/f'{nm}-decoded.bin','<f8').reshape(-1,3)/.00555;b=np.fromfile(q/f'{nm}-decoded.bin','<f8').reshape(-1,3)/.00555;V.append(a);delta.append(b-a)
rows=[]
for i in range(2):
 j=1-i;source=np.load(D/f'native-depth-{mode}-{i}.npz')['source'];reserve=np.maximum(-source,0);X=V[i][:N[i]];dX=delta[i][:N[i]]
 with nd.Mesh(V[j],F[j])as m:d,f,b,flag,w=m.query(X)
 assert not np.any(flag);dep=np.maximum(np.maximum(-d,0)-reserve-.1,0);active=np.flatnonzero(dep>0);ids=F[j][f[active]];near=np.einsum('ij,ijk->ik',b[active],V[j][ids]);dx=X[active]-near;normal=dx/np.linalg.norm(dx,axis=1)[:,None]*np.sign(d[active,None]);dNear=np.einsum('ij,ijk->ik',b[active],delta[j][ids]);signedDeriv=np.einsum('ij,ij->i',normal,dX[active]-dNear);pred=float(-2*np.dot(dep[active],signedDeriv));ss=[]
 def obj(t):
  U=V[j]+t*delta[j];W=X+t*dX
  with nd.Mesh(U,F[j])as m:a,face,bary,flags,w=m.query(W)
  assert not np.any((flags!=0)&(np.abs(a)>.001));r=np.maximum(np.maximum(-a,0)-reserve-.1,0);return float(r@r),a
 # Two independent shrinking central-difference scales, both whole
 # raw query sets; check tendency rather than insisting differentiability
 # at tied nearest features on seam/contact.
 for e in [.001,.0002]:
  hi,dh=obj(e);lo,dl=obj(-e);fd=(hi-lo)/(2*e);individual=(dh[active]-dl[active])/(2*e);er=np.abs(individual-signedDeriv);ss.append({'epsilon':e,'finiteDifferenceSeverityDerivative':fd,'analyticDerivative':pred,'relativeError':abs(fd-pred)/max(abs(pred),1e-12),'medianPointDerivativeErrorMm':float(np.median(er)),'p99PointDerivativeErrorMm':float(np.quantile(er,.99)),'maxPointDerivativeErrorMm':float(er.max())})
 q={'mode':mode,'query':names[i],'activePoints':len(active),'scales':ss};rows.append(q);print(q,flush=True)
(D/f'depth-gradient-{mode}-1330.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
