"""Additional targeted adaptive stress-test of triangles near the
former dense bone witness regions. Not a full-surface or clinical
certificate. Same unchanged 0.1 mm criterion."""
from pathlib import Path
s=Path('research/20261231-1630/adaptive-bone-surface1630.py').read_text()
s=s.replace("ids=np.flatnonzero(broad);outside=int((~broad).sum());","""prior=np.load(G/('dense-h2-'+bone+'-patchguard-H2.npz'))['sourceMm'];loc=((Sx.min(1)<=prior.max(0)+2)&(Sx.max(1)>=prior.min(0)-2)).all(1);ids=np.flatnonzero(broad&loc);outside=0;""")
s=s.replace("if len(T0)>500000","if len(T0)>500000").replace("for level in range(7)","for level in range(8)").replace("if level==6:break","if level==7:break")
s=s.replace("T0=T0[~cert];T1=T1[~cert];pid=pid[~cert]","keep=(~cert)&((val.max(1)>=.07)if level==0 else True);T0=T0[keep];T1=T1[keep];pid=pid[keep]")
s=s.replace("adaptive-bone-surface1630.json","adaptive-near-witness1630.json").replace("remainingOriginalAtStart=int(broad.sum())","remainingOriginalAtStart=int((broad&loc).sum())")
exec(compile(s,'adaptive-near','exec'))
