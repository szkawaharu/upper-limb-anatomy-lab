"""Relaxed linear maximum-minimum projection screen on original LAT pins
and numerically mandatory lattice nodes, at measured135. Matrix entries
bounded [-1,1] include every proper rotation but also nonrotations; positive
optimum not a rotation certificate, failure only a numerical chosen-basis
screen. No geometry, source owner, material threshold or bone pose change."""
from pathlib import Path
import importlib.util,numpy as np,json
from scipy.optimize import linprog,minimize
from scipy.spatial.transform import Rotation
sp=importlib.util.spec_from_file_location('mat','research/20261231-1000/component-material1000.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);p=m.p;g=p.g;g.grp=np.zeros_like(g.grp);g.X=np.load('research/20261229-2330/native-lat-source2330.npz')['X'].copy()
rig=g.rigs[135];ref=json.load(open('../grid1830/lat-common-screen1830.json'));rows=[];out=Path('../grid1830/lat-reference-relax1830.json')
for mode in ['fixed','slide']:
 baseR=np.array(next(q['matrix']for q in ref['referenceChoices']if q['mode']==mode))
 for h,phase in [(12,(0,0,0)),(8,(0,0,1)),(6,(0,0,0))]:
  lo,n,node,ix,pin,po,support,V,d,inf=p.constraint(0,mode,h,phase,135);X=g.X[pin];Y=X.copy()
  for k in [1,2]:Y[po==k]=g.transform(X[po==k],k,rig)
  mask=np.sum(V*V,axis=0)>1-1e-10;X=np.r_[X,node[support[mask]]];Y=np.r_[Y,(V.T@d)[mask]]
  i,j=np.triu_indices(len(X),1);A=X[i]-X[j];B=Y[i]-Y[j];den=np.sum(A*A,1);valid=den>1e-12;A=A[valid];B=B[valid];den=den[valid];C=(B[:,:,None]*A[:,None,:]).reshape(-1,9)/den[:,None]
  # Cutting-plane LP over nine matrix entries and min projection margin.
  x=baseR.ravel();sel=set(np.argsort(C@x)[:100].tolist());lp=None
  for it in range(30):
   q=np.array(sorted(sel));lp=linprog(np.r_[np.zeros(9),-1.],A_ub=np.c_[-C[q],np.ones(len(q))],b_ub=np.zeros(len(q)),bounds=[(-1,1)]*9+[(None,None)],method='highs')
   assert lp.success,lp.message;v=C@lp.x[:9];diff=lp.x[-1]-v;bad=np.flatnonzero(diff>1e-8)
   if not len(bad):break
   picks=bad[np.argsort(diff[bad])[-100:]];sel.update(picks.tolist())
  # Rotation refinement from best fraction and nearest proper rotation of LP matrix.
  U,_,VT=np.linalg.svd(lp.x[:9].reshape(3,3));U[:,-1]*=np.linalg.det(U@VT);starts=[baseR,U@VT];best=None
  for R0 in starts:
   sel0=set(np.argsort(C@R0.ravel())[:50].tolist());r0=Rotation.from_matrix(R0).as_rotvec();x0=np.r_[r0,(C@R0.ravel()).min()]
   for it2 in range(8):
    q=np.array(sorted(sel0));opt=minimize(lambda v:-v[3],x0,method='SLSQP',constraints={'type':'ineq','fun':lambda v:C[q]@Rotation.from_rotvec(v[:3]).as_matrix().ravel()-v[3]},bounds=[(-np.pi,np.pi)]*3+[(None,None)],options={'maxiter':80,'ftol':1e-10})
    rv=Rotation.from_rotvec(opt.x[:3]).as_matrix();pr=C@rv.ravel();x0=np.r_[opt.x[:3],pr.min()];bad=np.flatnonzero(opt.x[3]-pr>1e-8)
    if not len(bad):break
    sel0.update(bad[np.argsort(pr[bad])[:50]].tolist())
   r=dict(minProjection=float(pr.min()),belowP005=int((pr<.005).sum()),matrix=rv.tolist(),optimizationSuccess=bool(opt.success))
   if best is None or r['minProjection']>best['minProjection']:best=r
  row=dict(mode=mode,h=h,phase=phase,pins=len(pin),mandatoryNodes=int(mask.sum()),pairs=len(C),baseMin=float((C@baseR.ravel()).min()),relaxedLPMarginUpper=float(lp.x[-1]),relaxedLPVerifiedMin=float(v.min()),relaxedRowsUsed=len(sel),relaxedFullConstraintCheck=bool(v.min()>=lp.x[-1]-1e-8),bestProperRotation=best)
  rows.append(row);out.write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2)+'\n');print(row,flush=True)
