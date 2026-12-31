"""Target the three unique newly sampled clavicle points outside H2
cube (18 repeated adaptive leaf-vertex hits). Retain actual owner
constraints, material and protected patch; add dense neighbor samples.
Numeric optimization only until exact assembled audit."""
from pathlib import Path
p0=Path('research/20261231-1630/dense-scapula-h4-correct1630.py').read_text();old="exec(compile(p,'dense-scapula-h4-correct','exec'))";exec(compile(p0.rsplit(old,1)[0],'dense-scap-prepare','exec'))
patch=r"""
s=s.replace("tag=seed+'-dense-scap1630'","tag=seed+'-adaptive1630'")
s=s.replace("witness=np.load(dr/'crease-dense-h2-scapula-crease-H2.npz');vp=witness['sourceMm'];","receipt=json.load(open(dr/'adaptive-bone-surface1630.json'));vp=np.unique(np.asarray([x['sourceMm']for rr in receipt['rows']for x in rr['adverseWitnesses']]),axis=0);assert len(vp)==3;")
s=s.replace("near=dense[inside];prior=","near=np.r_[dense[inside],vp];prior=")
s=s.replace("creaseWeight=100.","creaseWeight=100.")
s=s.replace("trust=.08","trust=.02")
"""
p=p.replace('HOOK=guard+needle','guard += '+repr(patch)+'\nHOOK=guard+needle')
exec(compile(p,'adaptive-h4-correct','exec'))
