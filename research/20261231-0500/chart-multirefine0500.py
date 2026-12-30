"""Single source topology for 30/60/90/135 movement-aware chart: screen
every area-only failing original parent for isolated dyadic refinement,
require ALL four actual poses' child edges/areas to pass unchanged band.
Source shape and ownership exact; no pose-dependent mesh swapping."""
from pathlib import Path
import numpy as np,json,importlib.util
D=Path('work0500/results');R=Path('/tmp/stock-trap-high0330/reference');sp=importlib.util.spec_from_file_location('chart',Path('work0500/chart-map0500.py'));cm=importlib.util.module_from_spec(sp);sp.loader.exec_module(cm);N=lambda a:np.linalg.norm(a,axis=-1)
def grid(n):
 ids={};p=[]
 for i in range(n+1):
  for j in range(n+1-i):ids[(i,j)]=len(p);p.append([(n-i-j)/n,i/n,j/n])
 f=[]
 for i in range(n):
  for j in range(n-i):
   f.append([ids[(i,j)],ids[(i+1,j)],ids[(i,j+1)]])
   if i+j<n-1:f.append([ids[(i+1,j)],ids[(i+1,j+1)],ids[(i,j+1)]])
 return np.array(p),np.array(f)
rows=[]
for k in cm.keys:
 X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float);F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);Ys={a:np.fromfile(D/f'{k}-chartbest-{a}.f32','<f4').reshape(-1,3)for a in cm.angles};T=X[F];le=N(T-T[:,[1,2,0]]);ar=N(np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]));edgePass=np.ones(len(F),bool);areaBad=np.zeros(len(F),bool)
 for a,Y in Ys.items():
  U=Y[F].astype(float);er=N(U-U[:,[1,2,0]])/le;rr=N(np.cross(U[:,1]-U[:,0],U[:,2]-U[:,0]))/ar;edgePass&=((er>=.5)&(er<=2)).all(1);areaBad|=(rr<.5)|(rr>2)
 remain=np.flatnonzero(areaBad&edgePass).tolist();resolved={};trials=[];print(k,'anyAreaBad',int(areaBad.sum()),'eligible',len(remain),flush=True)
 for n in (2,4,8,16,32):
  if not remain:break
  a=np.array(remain);p,f=grid(n);V=np.einsum('ij,njk->nik',p,X[F[a]]);Ts=V[:,f];le=N(Ts-Ts[:,:,[1,2,0]]);ar=N(np.cross(Ts[:,:,1]-Ts[:,:,0],Ts[:,:,2]-Ts[:,:,0]));good=np.ones(len(a),bool);corner=[int(np.flatnonzero((p==np.eye(3)[i]).all(1))[0])for i in range(3)]
  for angle,Y0 in Ys.items():
   W=cm.mapworld(V.reshape(-1,3),angle).reshape(V.shape);W[:,corner]=Y0[F[a]];Us=W[:,f].astype(float);er=N(Us-Us[:,:,[1,2,0]])/le;rr=N(np.cross(Us[:,:,1]-Us[:,:,0],Us[:,:,2]-Us[:,:,0]))/ar;good&=((er>=.5)&(er<=2)).all((1,2))&((rr>=.5)&(rr<=2)).all(1)
  for fi in a[good]:resolved[int(fi)]=n
  remain=a[~good].tolist();trials.append({'division':n,'tested':len(a),'resolved':int(good.sum()),'remaining':len(remain)});print(k,n,trials[-1],flush=True)
 rows.append({'muscle':k,'anyAreaBad':int(areaBad.sum()),'eligible':int((areaBad&edgePass).sum()),'resolved':len(resolved),'remaining':remain,'targetDivisions':resolved,'trials':trials})
 (D/'chart-multirefine0500.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
