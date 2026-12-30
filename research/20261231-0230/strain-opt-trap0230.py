"""Exploratory local source-space strain least squares, fixed original/proximate
owners and stock boundary. Independent shape and contact gates still required."""
import numpy as np,json,sys
from scipy.optimize import least_squares
from scipy.sparse import lil_matrix
from pathlib import Path
D=Path('work0230trap');Q=Path('/tmp/trap-field-diagnostic0230')
exec(Path(D/'local-trap-mask0230.py').read_text().split('data=[]')[0])
a=float(sys.argv[1]);rad=int(sys.argv[2]);V=read(Q/f'v59TrapUpper-{a:g}.f32').astype(float);B=read(Q/f'base-{a:g}.f32').astype(float);P0=read(D/f'harmonic-{rad}-{a:g}.f32').astype(float)
mv=np.flatnonzero(np.any(P0!=V,axis=1));assert not protected[mv].any();m=np.full(len(V),-1,int);m[mv]=np.arange(len(mv));Ee=E[(m[E]>=0).any(1)];Tt=F[(m[F]>=0).any(1)]
norm=lambda x:np.linalg.norm(x,axis=-1)
le0=norm(X[Ee[:,1]]-X[Ee[:,0]]);ar0=norm(np.cross(X[Tt[:,1]]-X[Tt[:,0]],X[Tt[:,2]]-X[Tt[:,0]]));d=P0[mv]-V[mv]
be=B[Ee[:,1]]-B[Ee[:,0]];bn=np.cross(B[Tt[:,1]]-B[Tt[:,0]],B[Tt[:,2]]-B[Tt[:,0]]);bnorm=bn/np.maximum(norm(bn)[:,None],1e-20);n=len(mv);ne=len(Ee);nt=len(Tt)
# normalized edge strain and area shape, target base normal orientation, position regularization.
def residual(x):
 P=V.copy();P[mv]=P0[mv]+x.reshape(-1,3)*S;E1=P[Ee[:,1]]-P[Ee[:,0]];A1=np.cross(P[Tt[:,1]]-P[Tt[:,0]],P[Tt[:,2]]-P[Tt[:,0]])
 er=norm(E1)/np.maximum(le0,1e-20);ar=norm(A1)/np.maximum(ar0,1e-20);signed=np.sum(A1*bnorm,axis=1)/np.maximum(ar0,1e-20)
 return np.r_[.07*x, .45*((E1-be)/np.maximum(le0[:,None],1e-20)).ravel(), 4*np.maximum(er-1.95,0),4*np.maximum(.55-er,0),4*np.maximum(ar-1.95,0),4*np.maximum(.55-ar,0),2*np.maximum(.15-signed,0)]
J=lil_matrix((3*n+5*ne+3*nt,3*n),dtype=np.int8)
for i in range(n):
 for k in range(3):J[3*i+k,3*i+k]=1
for i,e in enumerate(Ee):
 cols=[3*m[v]+k for v in e if m[v]>=0 for k in range(3)]
 for j in [3*n+3*i,3*n+3*i+1,3*n+3*i+2,3*n+3*ne+i,3*n+4*ne+i]:J[j,cols]=1
for i,e in enumerate(Tt):
 cols=[3*m[v]+k for v in e if m[v]>=0 for k in range(3)]
 for j in [3*n+5*ne+i,3*n+5*ne+nt+i,3*n+5*ne+2*nt+i]:J[j,cols]=1
r0=residual(np.zeros(n*3));x=least_squares(residual,np.zeros(n*3),jac_sparsity=J.tocsr(),max_nfev=120,ftol=1e-7,gtol=1e-7,xtol=1e-7,verbose=0);P=V.copy();P[mv]=P0[mv]+x.x.reshape(-1,3)*S;P=P.astype('<f4');assert np.array_equal(P[protected],V.astype('<f4')[protected]);P.tofile(D/f'strain-{rad}-{a:g}.f32')
ev,av=stats(V);ec,ac=stats(P.astype(float));res={'scope':__doc__,'angle':a,'radius':rad,'sha':H(P.tobytes()),'nfev':x.nfev,'cost0':float(r0@r0/2),'cost':float(x.cost),'status':int(x.status),'stock':report(ev,av),'candidate':report(ec,ac),'newEdgeOver2':int(((ev<=2)&(ec>2)).sum()),'newEdgeBelowHalf':int(((ev>=.5)&(ec<.5)).sum()),'newAreaOver2':int(((av<=2)&(ac>2)).sum()),'newAreaBelowHalf':int(((av>=.5)&(ac<.5)).sum()),'maxChangeMm':float(np.linalg.norm(P.astype(float)-V,axis=1).max()/S),'releaseReady':False}
if a in (30,60):
 j,k=(0,1)if a==30 else(8,9);c=r['frames'][j]['camera'];box=(335,157,403,203);x0,y0,x1,y1=box;img=np.asarray(Image.open(A/f'ablation-{j}.png').convert('RGBA'));hid=np.asarray(Image.open(A/f'ablation-{k}.png').convert('RGBA'));bg=img[30,700,:3].astype(int);fg=lambda z:np.any(np.abs(z.astype(int)-bg)>4,axis=2);flap=fg(img[y0:y1,x0:x1,:3])&~fg(hid[y0:y1,x0:x1,:3]);I,_=raster(project(P,c),F,box);res['removedCpuOriginalAblationPixels']=int((flap&(I<0)).sum())
(D/f'strain-{rad}-{a:g}.json').write_text(json.dumps(res,indent=2));print(res)
