"""For 135-degree high common map, test isolated original area-failed
source triangles with dyadic subdivisions and identical analytic map.
Require every child edge/area 0.5–2, not just smaller area error. Target
only original parents with no original failed edge. Research diagnostic."""
from pathlib import Path
import importlib.util,numpy as np,json
D=Path('work0430/results');O=Path('work0500/results');R=Path('/tmp/stock-trap-high0330/reference')
sp=importlib.util.spec_from_file_location('high',Path('work0500/high-map0500.py'));cm=importlib.util.module_from_spec(sp);sp.loader.exec_module(cm);S=.00555;N=lambda x:np.linalg.norm(x,axis=-1)
def grid(n):
 ids={};p=[]
 for i in range(n+1):
  for j in range(n+1-i):
   ids[(i,j)]=len(p);p.append([(n-i-j)/n,i/n,j/n])
 f=[]
 for i in range(n):
  for j in range(n-i):
   f.append([ids[(i,j)],ids[(i+1,j)],ids[(i,j+1)]])
   if i+j<n-1:f.append([ids[(i+1,j)],ids[(i+1,j+1)],ids[(i,j+1)]])
 return np.array(p),np.array(f)
res=[];target={}
for k in cm.keys:
 X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float);Y=np.fromfile(D/f'{k}-high-x-0-0.25-0.5-135.f32','<f4').reshape(-1,3);F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3)
 T=X[F];U=Y[F].astype(float);length=lambda z:N(z-z[:,[1,2,0]])
 er=length(U)/length(T);ar=lambda z:N(np.cross(z[:,1]-z[:,0],z[:,2]-z[:,0]));rr=ar(U)/ar(T);bad=(rr<.5)|(rr>2);passingEdge=((er>=.5)&(er<=2)).all(1);remain=np.flatnonzero(bad&passingEdge).tolist();print(k,'areaBad',int(bad.sum()),'area-only parents',len(remain),flush=True);m={};trials=[]
 for n in (2,4,8,16,32):
  if not remain:break
  bary,f=grid(n);a=np.array(remain);V=np.einsum('ij,njk->nik',bary,X[F[a]]);W=cm.realmap(V.reshape(-1,3)).reshape(V.shape)
  # Original corner bytes must be kept exactly, as on actual surface.
  corner=[int(np.flatnonzero((bary==np.eye(3)[i]).all(1))[0])for i in range(3)]
  W[:,corner]=Y[F[a]];Ts=V[:,f];Us=W[:,f].astype(float);e=N(Us-Us[:,:,[1,2,0]])/N(Ts-Ts[:,:,[1,2,0]]);ar1=N(np.cross(Us[:,:,1]-Us[:,:,0],Us[:,:,2]-Us[:,:,0]))/N(np.cross(Ts[:,:,1]-Ts[:,:,0],Ts[:,:,2]-Ts[:,:,0]));ok=((e>=.5)&(e<=2)).all((1,2))&((ar1>=.5)&(ar1<=2)).all(1)
  for fi in a[ok]:m[int(fi)]=n
  remain=a[~ok].tolist();trials.append({'divisions':n,'tested':len(a),'passing':int(ok.sum()),'remaining':len(remain)});print(k,n,trials[-1],flush=True)
 target[k]=m;res.append({'muscle':k,'originalAreaBad':int(bad.sum()),'eligibleAreaOnly':int((bad&passingEdge).sum()),'isolatedResolved':len(m),'remainingUnresolved':remain,'targetDivisions':m,'trials':trials})
 (O/'high-shape-subdivision0500.json').write_text(json.dumps({'scope':__doc__,'rows':res,'releaseReady':False},indent=2))
