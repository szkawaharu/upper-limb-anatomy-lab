"""Diagnostic fractional blend of approved *separate* sliding candidate
toward the fixed baseline. No accepted continuous trajectory."""
from pathlib import Path
import numpy as np,json,hashlib,sys
exec(Path('../../work1000/results/sliding-variant1000.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work1030/results');name=sys.argv[1];q=np.load(OUT/name);v=orig.copy();v[q['index']]=q['position'];assert np.array_equal(v[fix],raw[fix]);diff=v.astype(float)-raw.astype(float);rows=[]
for a in [.0625,.125,.25,.5,.75,1.]:
 z=(raw.astype(float)+a*diff).astype('<f4');z[fix]=raw[fix];new=z.astype(float)/S;parts=[]
 for part in [7,8]:
  f=Ffull[(labs[Ffull]==part).all(1)];Q,ar=basis(rest,f);ctr=rest[np.unique(f)].mean(0);m0,s0=measures(rest,cur,f,Q,ar,ctr);m1,s1=measures(rest,new,f,Q,ar,ctr);b0=(s0[:,0]>2)|(s0[:,1]<.5);b1=(s1[:,0]>2)|(s1[:,1]<.5);parts.append({'part':part,**m1,'priorVolume':m0['volume'],'volumeDeltaPercent':100*(m1['volume']/m0['volume']-1),'newDirection':int((b1&~b0).sum()),'removedDirection':int((b0&~b1).sum())})
 ids=np.flatnonzero(np.any(z!=orig,1));p=OUT/f'sliding-coupled-blend-{a:g}1030.npz';np.savez_compressed(p,index=ids.astype('<u4'),position=z[ids],latCount=nlat);d=N(new[ambiguous]-cur[ambiguous]);row={'fraction':a,'parts':parts,'ambiguousMotionMm':np.quantile(d,[0,.5,1]).tolist(),'sha':H(p.read_bytes()),'totals':{k:sum(r[k]for r in parts)for k in ['directionBad','edgeBad','areaBad','newDirection','removedDirection']}};rows.append(row);print(a,row['totals'],row['ambiguousMotionMm'],flush=True)
(OUT/'sliding-coupled-blend1030.json').write_text(json.dumps({'scope':__doc__,'sourceCandidate':name,'rows':rows,'releaseReady':False},indent=2))
