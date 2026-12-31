"""Target remaining shallow bone breaches with L1+L2 excess penalty.
The original owner equations, shape bounds, ray fit, existing source
reserve and no-new mixed separation guard remain unchanged. Do not
demand strict decrease of the mixed proxy when optimizing bone; require
non-worsening and independent exact post-audit. Research only."""
from pathlib import Path
# Build same seed-fidelity priority variant, modifying only objective.
p0=Path('research/20261231-1600/middle-contact-priority1600.py').read_text()
old="exec(compile(p,'middle-contact-priority-wrapper','exec'))"
exec(compile(p0.rsplit(old,1)[0],'priority-source-prepare','exec'))
extra=r"""
s=s.replace("tag=seed+'-priority1600'","tag=seed+'-bonefinish1600'")
s=s.replace("val=float(ex@ex+4*(new@new))","val=float(ex@ex+4*(new@new)+.5*ex.sum())")
s=s.replace("G=-2*(ex+4*new)[rows,None]*self.rot.apply(dr)","G=-(2*(ex+4*new)+.5*(ex>0))[rows,None]*self.rot.apply(dr)")
s=s.replace("GG+=5.0*G","GG+=(5.0/12)*G")
s=s.replace("+60*contactLoss","+5*contactLoss")
s=s.replace("and v['contactProxyLoss']<q['contactProxyLoss']-1e-8:","and v['contactProxyLoss']<=q['contactProxyLoss']+1e-8 and v['bad']<=q['bad']:")
"""
p=p.replace('HOOK=guard+needle','guard += '+repr(extra)+'\nHOOK=guard+needle')
exec(compile(p,'middle-bone-finish-wrapper','exec'))
