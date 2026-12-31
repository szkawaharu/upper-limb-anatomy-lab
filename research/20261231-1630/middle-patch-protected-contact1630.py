"""Continue contact-priority separation outside the already verified
local H2 patch. Freeze every global H4 node in the full patch cube,
including its boundary, as well as existing source owner supports.
No source owner reassignment, new bone point violations, or loosened
material bounds. Exact full assembled surface audit still required."""
from pathlib import Path
p0=Path('research/20261231-1600/middle-contact-priority1600.py').read_text()
old="exec(compile(p,'middle-contact-priority-wrapper','exec'))"
exec(compile(p0.rsplit(old,1)[0],'priority-source-prepare','exec'))
extra=r"""
s=s.replace("tag=seed+'-priority1600'","tag=seed+'-patchguard1630'")
s=s.replace("N=len(node);ia,ib=",'''N=len(node);localPatch=np.load(Path('../grid1500')/'middle-last-local-h2-1600.npz');patchNodes=np.flatnonzero(((node>=localPatch['lo'])&(node<=localPatch['lo']+(localPatch['n']-1)*2)).all(1));assert len(patchNodes)==216;fixed=np.unique(np.r_[fixed,patchNodes]);print('frozen H4 patch nodes',len(patchNodes),flush=True);ia,ib=''')
# Weight contact while preserving old shape and soft source ray fit.
s=s.replace("or q['newVsChart'] or q['seedMaxMovementMm']>1.)","or q['newVsChart'] or q['newVsOld'] or q['seedMaxMovementMm']>1.)")
s=s.replace("time.time()-ts>300","time.time()-ts>360")
"""
p=p.replace('HOOK=guard+needle','guard += '+repr(extra)+'\nHOOK=guard+needle')
exec(compile(p,'middle-patch-protected-contact','exec'))
