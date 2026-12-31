"""Nested H8 warm start of high135 H16 bone-aware chart. Preserve original
raw and virtual owner fixed points. No new topology or release acceptance."""
from pathlib import Path
import sys
s=Path('research/20261231-1830/middle-high-chart1830.py').read_text()
exec(compile(s[:s.index("exec(compile(s,'middle-high-chart1830','exec'))")],'nested-source','exec'))
exec(compile(s[:s.index('hist=[];selected={}')],'nested-prep','exec'))
assert h==8;seed='middle-high-a135-h16-1830-admm025trial-boneguard1830';z=np.load(D/(seed+'.npz'));assert float(z['step'])==16
j0,w0=g.weights(node,z['lo'],z['n'],16.);Y=np.einsum('ij,ijk->ik',w0,z['field'][j0]);err=float(np.max(np.abs(Y[fixed]-ref[fixed])));assert err<1e-10;Y[fixed]=ref[fixed];q=assess(Y);assert good(q)
tag='middle-high-a135-h8-1830-nestedguard';np.savez_compressed(D/(tag+'.npz'),lo=lo,n=n,step=h,field=Y,referenceRotation=T,pinScapula=fixed)
(D/(tag+'.json')).write_text(json.dumps(dict(scope=__doc__,seed=seed,fieldSHA=H(Y.tobytes()),metrics=q,maxOwnerSupportRoundoffMm=err,releaseReady=False),indent=2));print(q,flush=True)
