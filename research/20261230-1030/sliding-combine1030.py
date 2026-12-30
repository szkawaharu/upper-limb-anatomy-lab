"""Combine matched source sheets for contact-constrained comparison;
original fixed model and all real attachment points unchanged."""
from pathlib import Path
import numpy as np,json,hashlib,sys
exec(Path('../../work1000/results/sliding-variant1000.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work1030/results');mode=sys.argv[1];it=int(sys.argv[2]);v=raw.copy();parts=[]
for part in [7,8]:
 p=OUT/f'sliding-{mode}-{part}-guard-0.0015-0-{it}1030.npz';q=np.load(p);z=orig.copy();z[q['index']]=q['position'];sel=labs==part;v[sel]=z[sel];parts.append({'part':part,'sha':H(p.read_bytes())})
assert np.array_equal(v[fix],raw[fix]);old=raw.astype(float)/S;new=v.astype(float)/S
rows=[]
for k in np.unique(labs):
 f=Ffull[(labs[Ffull]==k).all(1)];Q,ar=basis(rest,f);ctr=rest[np.unique(f)].mean(0);m,s=measures(rest,new,f,Q,ar,ctr);b0,s0=measures(rest,old,f,Q,ar,ctr);rv=measures(rest,rest,f,Q,ar,ctr)[0]['volume'];rows.append({'part':int(k),**m,'priorDirectionBad':b0['directionBad'],'priorEdgeBad':b0['edgeBad'],'priorAreaBad':b0['areaBad'],'volumeRatio':m['volume']/rv if abs(rv)>1e-12 else None,'maxIncrementMm':float(N(new[labs==k]-old[labs==k]).max())})
j=np.flatnonzero(np.any(v!=orig,1));p=OUT/f'sliding-combined-{mode}-{it}1030.npz';np.savez_compressed(p,index=j.astype('<u4'),position=v[j],latCount=nlat)
d=N(new[ambiguous]-old[ambiguous]);r={'scope':__doc__,'parts':parts,'remainingSourcePinsExact':bool(np.array_equal(v[pins[owners!=1]],raw[pins[owners!=1]])),'coincidentAndOtherPinsExact':bool(np.array_equal(v[fix],raw[fix])),'modelScapulaPointsChanged':int((d>1e-6).sum()),'modelScapulaPointMotionMm':np.quantile(d,[0,.5,1]).tolist(),'totals':{k:sum(r[k]for r in rows)for k in ['edgeBad','areaBad','directionBad','priorDirectionBad','priorEdgeBad','priorAreaBad']},'rows':rows,'candidateSHA':H(p.read_bytes()),'releaseReady':False}
(p.with_suffix('.json')).write_text(json.dumps(r,indent=2));print(json.dumps({k:v for k,v in r.items()if k!='rows'},indent=2))
