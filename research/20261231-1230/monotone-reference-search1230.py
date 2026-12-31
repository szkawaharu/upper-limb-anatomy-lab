"""Search arbitrary bounded 3x3 reference T for strictly positive global
monotone pin-pair projections, using stored source and posed constraints
from guarded slide LAT plus neighboring static stock endpoint proxies.
Cutting-plane LP on ten variables; if feasible, still no material-map
proof. If LP finds zero max lower margin, attempt exact rational convex
combination witness on its active pair subset; only proves no common
linear-reference strong monotonicity for these stored point targets."""
from pathlib import Path
base=Path('research/20261231-1230/shared-neighbor-pin-screen1230.py').read_text()
a=base.index("for label in [");b=base.index(" z=np.load",a);base=base[:a]+"for label in ['commonrefine-slide-h12-p000-w2.5']:\n"+base[b:]
i=base.index(' sol=[];result=[]')
rep=""" from scipy.optimize import linprog
 import time
 t0=time.time();ix=np.flatnonzero(types=='LAT');jj=np.flatnonzero((types!='LAT')&(owners=='trunk'));constraints={};history=[];won=None;final=None
 def row(i,j):
  a=src[i]-src[j];b=Y[i]-Y[j];den=float(a@a)
  if den==0:return None
  return np.outer(a,b).ravel()/den
 def scan(T,top=3):
  worst=[];minimum=np.inf
  for start in range(0,len(ix),32):
   ii=ix[start:start+32];d=src[ii,None]-src[jj];dy=Y[ii,None]-Y[jj];den=np.sum(d*d,axis=2);val=np.divide(np.einsum('...i,ij,...j->...',d,T,dy),den,out=np.full(den.shape,np.inf),where=den>0)
   ids=np.argpartition(val.ravel(),min(top,len(val.ravel())-1))[:top]
   for k in ids:
    a,b=np.unravel_index(k,val.shape);worst.append((float(val[a,b]),int(ii[a]),int(jj[b])))
   minimum=min(minimum,float(val.min()))
  return minimum,sorted(worst)
 _,w=scan(z['referenceRotation'].T)
 for _,i,j in w:constraints[(i,j)]=row(i,j)
 for it in range(32):
  items=list(constraints);A=np.array([constraints[x]for x in items]);C=np.c_[-A,np.ones(len(A))];obj=np.r_[np.zeros(9),-1.];ans=linprog(obj,A_ub=C,b_ub=np.zeros(len(A)),bounds=[(-1.,1.)]*9+[(None,None)],method='highs');assert ans.success
  T=ans.x[:9].reshape(3,3);margin=float(ans.x[-1]);mn,w=scan(T);history.append({'iteration':it,'activeRows':len(A),'lpUpperMargin':margin,'globalMin':mn,'determinant':float(np.linalg.det(T))});print(history[-1],flush=True);final=(items,A,ans,T,margin,mn)
  if margin<1e-8 or mn>=margin-1e-7:break
  for v,i,j in w:
   if v<margin-1e-7:constraints[(i,j)]=row(i,j)
  if time.time()-t0>150:break
 items,A,ans,T,margin,mn=final;dual=-ans.ineqlin.marginals;active=np.flatnonzero(dual>1e-8);certificate=None
 # If optimum zero the active dual weighted pair rows nearly sum to 0.
 # Use exact rational stored source and posed positions for those rows;
 # solve exact convex combination when enough independent equations.
 if margin<1e-8 and len(active)<=30:
  try:
   import sympy as sy
   exact=[];refs=[]
   for k in active:
    i,j=items[k];u=[Q(float(src[i,l]))-Q(float(src[j,l]))for l in range(3)];v=[Q(float(Y[i,l]))-Q(float(Y[j,l]))for l in range(3)];d=sum(x*x for x in u);exact.append([sy.Rational(x*y/d)for x in u for y in v]+[sy.Rational(1)]);refs.append({'LATSourceIndex':int(rid[i]),'LATOwner':str(owners[i]),'stockMuscle':str(types[j]),'stockSourceIndex':int(rid[j]),'sourceLAT':src[i].tolist(),'sourceStock':src[j].tolist(),'targetLAT':Y[i].tolist(),'targetStock':Y[j].tolist()})
   E=sy.Matrix(exact).T;b=sy.Matrix([0]*9+[1]);sol=E.gauss_jordan_solve(b)[0]
   if not any(x.free_symbols for x in sol)and all(x>=0 for x in sol)and E*sol==b:
    certificate={'weights':[str(x)for x in sol],'pairs':refs,'exactCombinationZero':True,'scope':'Stored binary64 source/target coordinates interpreted as exact dyadic rational numbers.'}
  except Exception as e:print('exact dual not obtained',type(e).__name__,str(e)[:120],flush=True)
 out={'scope':__doc__,'label':label,'globalPairs':len(ix)*len(jj),'lpUpperMargin':margin,'globalMinimum':mn,'referenceMatrix':T.tolist(),'matrixDeterminant':float(np.linalg.det(T)),'activeDualRows':len(active),'dualResidual':float(np.max(np.abs(A.T@dual),initial=0)),'exactZeroCombination':certificate,'history':history,'seconds':time.time()-t0,'releaseReady':False}
 (W/'monotone-reference-search1230.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k not in ['history','exactZeroCombination']},flush=True)
"""
base=base[:i]+rep
exec(compile(base,'global-reference-search','exec'))
