"""Rerun multi-view fit after full surface validation detected a
0.1109 mm new scapula depth witness beyond the original 5 mm local
sample neighborhood. Expand source protection to 10 mm and explicitly
retain all four exact witness coordinates. Threshold remains 0.1 mm."""
from pathlib import Path
p=Path('research/20261231-1730/middle-multiview-guard1730.py').read_text().replace("tag=seed+'-multiview1730'","tag=seed+'-multiviewwide1730'").replace("distance_upper_bound=5.)[0]<5.","distance_upper_bound=10.)[0]<10.")
p=p.replace("assert not np.any(((near>=localPatch['lo'])&(near<=localPatch['lo']+(localPatch['n']-1)*2)).all(1))","w0=json.load(open('../grid1730/tight-bone-shoulder-1730.json'));outsideWitness=np.unique(np.asarray([r['sourceMm']for rr0 in w0['rows']for r in rr0['adverseWitnesses']]),axis=0);assert len(outsideWitness)==4;near=np.unique(np.r_[near,outsideWitness],axis=0);neari=((near>=localPatch['lo'])&(near<=localPatch['lo']+(localPatch['n']-1)*2)).all(1);near=near[~neari]")
exec(compile(p,'middle-multiview-wide','exec'))
