"""Independent source proximity diagnostic: no fabricated attachments,
same pair IDs and same constraints for all static candidates."""
from pathlib import Path
import numpy as np,json,hashlib,sys
exec(Path('../../work1000/results/sliding-variant1000.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work1030/results');q=np.load(OUT/'sliding-sheet-nearest1030.npz');sel=q['d']<=2.0;i=q['i'][sel];j=q['j'][sel];d=q['d'][sel];base=N(cur[i]-cur[j]);low=np.minimum(.5*d,base);hi=np.maximum(2*d,base+.025);rows=[]
for name in ['fixed']+sys.argv[1:]:
 v=raw.copy()
 if name!='fixed':
  q=np.load(OUT/name);v=orig.copy();v[q['index']]=q['position'];assert np.array_equal(v[fix],raw[fix])
 else:q=None
 x=v.astype(float)/S;dist=N(x[i]-x[j]);row={'model':name,'pairs':len(i),'upperViolation':int((dist>hi+.0001).sum()),'lowerViolation':int((dist<low-.0001).sum()),'maxOverUpperMm':float(np.max(dist-hi,initial=0)),'maxUnderLowerMm':float(np.max(low-dist,initial=0)),'medianPairDistanceMm':float(np.median(dist)),'additionalVsRestGt2':int(((dist-d)>2).sum()),'additionalVsRestGt5':int(((dist-d)>5).sum())};rows.append(row);print(row,flush=True)
(OUT/'sliding-relative-audit1030.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
