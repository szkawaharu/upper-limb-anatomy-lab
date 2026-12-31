"""Global strong-monotonicity necessary pin-pair screen for same current
common reference map with added existing stock trunk endpoint proxies.
Unlike same-tetra rank contradiction, this depends on chosen reference
matrix, not every possible injective map. Dense SVD independently screens
row consistency at current H12/H8 support and exact static constraints.
No source-pin change, no full common neighbor material or release claim."""
from pathlib import Path
base=Path('research/20261231-1230/shared-neighbor-pin-screen1230.py').read_text()
# Retain exact source/proxy pin inputs, add dense rank and monotone pair
# audit. Stop before redundant local-tet exhaustive check.
i=base.index(' sol=[];result=[]')
end=base.index(' rows.append(',i)
rep=""" # Dense SVD rank/consistent row subspace. Endpoint targets are source
 # coordinates or ordinary double rigid transforms, so residual numerical.
 aa=A.toarray();u,sv,v=np.linalg.svd(aa,full_matrices=False);sel=sv>sv[0]*1e-12;coef=v[sel].T@((u[:,sel].T@Y)/sv[sel,None]);res=np.linalg.norm(aa@coef-Y,axis=1)
 # Check every LAT declared owner point vs each stock static proxy inside
 # same convex ambient box, mathematical lower .005 strongly mono guard.
 ix=np.flatnonzero(types=='LAT');jj=np.flatnonzero((types!='LAT')&(owners=='trunk'));T=z['referenceRotation'].T;bad=0;minGap=0.;worst=None
 for start in range(0,len(ix),32):
  i=ix[start:start+32];d=src[i,None]-src[jj];dy=Y[i,None]-Y[jj];v0=np.einsum('...i,ij,...j->...',d,T,dy)-.005*np.sum(d*d,axis=2)
  bad+=int((v0< -1e-6).sum());a,b=np.unravel_index(v0.argmin(),v0.shape)
  if v0[a,b]<minGap:
   minGap=float(v0[a,b]);worst={'LATSourceIndex':int(rid[i[a]]),'LATOwner':str(owners[i[a]]),'stockMuscle':str(types[jj[b]]),'stockSourceIndex':int(rid[jj[b]]),'lowerInequalityGapMm2':minGap,'sourceDistanceMm':float(np.linalg.norm(d[a,b]))}
 rows.append({'label':label,'mode':mode,'rank':int(sel.sum()),'supportNodes':len(support),'combinedRows':len(src),'svdMaxResidualMm':float(res.max()),'svdResidualOver0.1mm':int((res>.1).sum()),'svdResidualRmsMm':float(np.sqrt(np.mean(res**2))),'svdMinRetainedSingular':float(sv[sel].min()),'globalPinPairsChecked':len(ix)*len(jj),'globalMonotoneViolations':bad,'minGapMm2':minGap,'worst':worst,'referenceMatrixSHA':H(T.tobytes()),'releaseReady':False});print(rows[-1],flush=True)
"""
base=base[:i]+rep+base[base.index("(W/'shared-neighbor-pin-screen1230.json')",end):]
base=base.replace("shared-neighbor-pin-screen1230.json","shared-neighbor-monotone1230.json")
exec(compile(base,'monotone-neighbor-pins','exec'))
