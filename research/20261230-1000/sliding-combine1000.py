"""Owner-approved type-2 *separate research* combination at 87°. Current
type-1 geometry and source-held 839 trunk/humerus points untouched; preserve
coincident seams and all non-ambiguous attachments. No accepted geometry."""
from pathlib import Path
import numpy as np,json,hashlib
exec(Path('../../work1000/results/sliding-variant1000.py').read_text().split('def solve_part(')[0])
v=raw.copy();parts=[];sourcePins=rd('sourceIndex')[rd('pins')];o=rd('owners')
for part in [7,8]:
 p=OUT/f'sliding-variant-{part}-free-0.0015-0-960900.npz';q=np.load(p);z=orig.copy();z[q['index']]=q['position'];sel=labs==part;v[sel]=z[sel];parts.append({'part':part,'sha':H(p.read_bytes())})
assert np.array_equal(v[fix],raw[fix]);old=raw.astype(float)/S;new=v.astype(float)/S
rows=[]
for k in np.unique(labs):
 f=Ffull[(labs[Ffull]==k).all(1)];Q,ar=basis(rest,f);ctr=rest[np.unique(f)].mean(0);m,s=measures(rest,new,f,Q,ar,ctr);b0,s0=measures(rest,old,f,Q,ar,ctr);rv=measures(rest,rest,f,Q,ar,ctr)[0]['volume'];rows.append({'part':int(k),**m,'priorDirectionBad':b0['directionBad'],'volumeRatio':m['volume']/rv if abs(rv)>1e-12 else None,'maxIncrementMm':float(N(new[labs==k]-old[labs==k]).max())})
j=np.flatnonzero(np.any(v!=orig,1));p=OUT/'sliding-combined-first1000.npz';np.savez_compressed(p,index=j.astype('<u4'),position=v[j],latCount=nlat)
amb=sourcePins[o==1];d=N(new[amb]-old[amb]);r={'scope':__doc__,'parts':parts,'remainingSourcePinsExact':bool(np.array_equal(v[sourcePins[o!=1]],raw[sourcePins[o!=1]])),'modelScapulaPointsChanged':int((d>1e-6).sum()),'modelScapulaPointMotionMm':np.quantile(d,[0,.5,1]).tolist(),'totals':{k:sum(r[k]for r in rows)for k in ['edgeBad','areaBad','directionBad','priorDirectionBad']},'rows':rows,'candidateSHA':H(p.read_bytes()),'releaseReady':False}
(OUT/'sliding-combined-first1000.json').write_text(json.dumps(r,indent=2));print(json.dumps({k:v for k,v in r.items()if k!='rows'},indent=2))
