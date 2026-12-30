"""Use exact original rig-derived harmonic owner targets at each new
sample, plus the established generic main correction and linearly blended
free-node contact correction from adjacent tested samples. Not a claim
of continuous nonlinear contact. True owner nodes and boundaries exact."""
from pathlib import Path
import numpy as np,json,hashlib,sys
D=Path('work1600');B=Path('work1300/results');C=Path('work1330/results');E=Path('work1430/results');H=lambda b:hashlib.sha256(b).hexdigest()
a=float(sys.argv[1]);m=sys.argv[2];g=np.load(D/f'harmonic-{m}-{a:g}.npz');W0=g['mapped'];lo=g['origin'];h=g['step'];n=g['sourceShape'];S=np.load(B/f'low-grid-owner-{m}1300.npz');lock=np.unique(np.r_[S['humerus'],S['scapula'],S['boundary']])
q=np.load(C/f'low025-main-{m}1330.npz');p=np.load(B/f'low-{m}-0.25-0.081300.npz');corr=q['mapped']-p['mapped'];assert np.all(corr.reshape(-1,3)[lock]==0)
def extra(a):
 if a not in [.09375,.125]:return np.zeros_like(W0)
 p=np.load(C/f'dense-corrected-{m}-{a:g}1330.npz');q=np.load(E/f'main-near-corrected-{a:g}-{m}1430.npz');v=q['mapped']-p['mapped'];assert np.all(v.reshape(-1,3)[lock]==0);return v
knots=[.0625,.09375,.125,.15625]
i=next(j for j in range(3) if knots[j]<=a<=knots[j+1]);x,y=knots[i:i+2];t=(a-x)/(y-x);z=extra(x)*(1-t)+extra(y)*t
W=W0+corr*(a/.25)+z;assert np.array_equal(W.reshape(-1,3)[lock],W0.reshape(-1,3)[lock]);np.savez_compressed(D/f'grid-{m}-{a:g}.npz',origin=lo,step=h,mapped=W,sourceShape=n,position=g['position'],sourceSHA=g['sourceSHA'])
out={'scope':__doc__,'mode':m,'angle':a,'harmonicSHA':H(W0.tobytes()),'candidateGridSHA':H(W.tobytes()),'actualRigOwnersExact':True,'extraCorrectionBrackets':[x,y],'extraCorrectionWeight':t,'maxAddedFreeNodeMm':float(np.linalg.norm(z.reshape(-1,3),axis=1).max()),'releaseReady':False}
(D/f'grid-{m}-{a:g}.json').write_text(json.dumps(out,indent=2));print(out)
