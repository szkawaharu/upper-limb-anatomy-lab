"""One independent trial-log pass from same base, all existing conditions
unchanged. Identify which nonlinear constraint limits visible gap
adjustment; do not adopt diagnostic output."""
from pathlib import Path
p=Path('research/20261231-1730/middle-multiview-wide1730.py').read_text()
# inject final replacement of the nested processed source into the base
# guard before execution. Use separate diagnostic output tag.
base=Path('research/20261231-1730/middle-multiview-guard1730.py').read_text()
base=base.replace("tag=seed+'-multiview1730'","tag=seed+'-diagnose1730'")
base=base.replace("distance_upper_bound=5.)[0]<5.","distance_upper_bound=10.)[0]<10.")
base=base.replace("assert not np.any(((near>=localPatch['lo'])&(near<=localPatch['lo']+(localPatch['n']-1)*2)).all(1))","near=near[~((near>=localPatch['lo'])&(near<=localPatch['lo']+(localPatch['n']-1)*2)).all(1)]")
needle="s=s.replace(\"time.time()-ts>360\",\"time.time()-ts>360\")"
assert needle in base
base=base.replace(needle,needle+'''
s=s.replace("U=Y+alpha*d;U[fixed]=Y[fixed];v=metrics(U)","U=Y+alpha*d;U[fixed]=Y[fixed];v=metrics(U)\\n  print('TRIAL',it,alpha,'good',good(v),'material',v['material']['badTets'],v['material']['monoBad'],'newBone',v['newVsChart'],v['newVsOld'],'badBone',v['bad'],'boneSeverityDelta',v['boneSeverity']-q['boneSeverity'],'mixedDelta',v['contactProxyLoss']-q['contactProxyLoss'],'rayDelta',v['rayFit']['loss']-q['rayFit']['loss'],'multiDelta',v['multiviewLoss']-q['multiviewLoss'],'objectiveDelta',v['loss']-q['loss'],flush=True)")
''')
exec(compile(base,'diagnose-multiview-step','exec'))
