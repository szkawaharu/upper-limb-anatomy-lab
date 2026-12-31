"""Necessary material upper stretch contradiction screen for guarded
slide + original stock static ambient proxy rows. Only a source straight
segment fully covered by retained material cells can use <=2x bound.
Exact rational traversed-cell coverage for witnesses; geometric target
distance computed numerically with large margin, no anatomical claims.
A conflict would reject this conservative common lattice, not all
possible material-local or separate-map approaches."""
from pathlib import Path
base=Path('research/20261231-1230/shared-neighbor-pin-screen1230.py').read_text();i=base.index('for label in [');j=base.index(' z=np.load',i);base=base[:i]+"for label in ['commonrefine-slide-h12-p000-w2.5']:\n"+base[j:];i=base.index(' sol=[];result=[]')
rep=""" from functools import lru_cache
 import itertools
 occ=z['retained'];moving=np.flatnonzero((types=='LAT')&(owners!='trunk'));static=np.flatnonzero((types!='LAT')&(owners=='trunk'));cands=[]
 for start in range(0,len(moving),32):
  i=moving[start:start+32];dx=src[i,None]-src[static];dy=Y[i,None]-Y[static];a=np.linalg.norm(dx,axis=2);b=np.linalg.norm(dy,axis=2);ii,jj=np.where((b>2*a+1e-4)&(a>1e-8))
  for l,k in zip(ii,jj):cands.append((float(b[l,k]/a[l,k]),int(i[l]),int(static[k]),float(a[l,k]),float(b[l,k])))
 cands.sort(reverse=True);proof=[];tested=0
 @lru_cache(None)
 def coord(i):return [ (Q(float(v))/S-Q(float(a)))/Q(h) for v,a in zip(keys[i],lo)]
 def cover(i,j):
  x=coord(i);y=coord(j);d=[y[k]-x[k]for k in range(3)];ts={Q(0),Q(1)}
  for k in range(3):
   if not d[k]:continue
   l,u=sorted([x[k],y[k]])
   for v in range(l.__ceil__(),u.__floor__()+1):
    t=(v-x[k])/d[k]
    if 0<t<1:ts.add(t)
  ts=sorted(ts);cells=[]
  for s,t in zip(ts[:-1],ts[1:]):
   p=[x[k]+(s+t)*d[k]/2 for k in range(3)];c=[v.__floor__()for v in p];opts=[[v-1,v]if p[k].denominator==1 else [v]for k,v in enumerate(c)]
   good=[x for x in itertools.product(*opts)if all(0<=x[k]<n[k]-1 for k in range(3))and occ[x]]
   if not good:return None
   cells.append(list(good[0]))
  return cells
 for ratio,i,j,a,b in cands:
  tested+=1;c=cover(i,j)
  if c is not None:
   proof.append({'LATSourceIndex':int(rid[i]),'LATOwner':str(owners[i]),'stockMuscle':str(types[j]),'stockSourceIndex':int(rid[j]),'sourceDistanceMm':a,'targetDistanceMm':b,'ratio':ratio,'exactCoveredCells':c,'sourceLAT':keys[i].tolist(),'sourceStock':keys[j].tolist(),'targetLATmm':Y[i].tolist(),'targetStockMm':Y[j].tolist()})
   if len(proof)>=30:break
 out={'scope':__doc__,'label':label,'movingLATPins':len(moving),'stockStaticProxyInside':len(static),'totalPairChecks':len(moving)*len(static),'over2DistanceRatioPairs':len(cands),'exactCoverageChecked':tested,'coveredMaterialContradictionWitnesses':proof,'completeCandidateCoverageScan':tested==len(cands),'releaseReady':False}
 (W/'shared-pin-material-bound1230.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='coveredMaterialContradictionWitnesses'},'witnesses',len(proof),flush=True)
"""
base=base[:i]+rep;exec(compile(base,'shared-source-segment-material-guard','exec'))
