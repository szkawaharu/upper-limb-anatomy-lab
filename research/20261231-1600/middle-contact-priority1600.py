"""Contact-priority variant of verified no-new mixed guard. Keep source
guide bone reserve and owner constraints, but penalize displacement
from the checked seed instead of pulling toward old invalid stock
shape. True ray fit and exact shape gates unchanged, local max raw
displacement <=1 mm. This is a separate comparison, not an adoption."""
from pathlib import Path
p=Path('research/20261231-1600/middle-near-guard1600.py').read_text()
# Insert after all source replacement code and before source execution.
# The nested previous wrapper uses HOOK, so append a direct replacement
# to the guard string before it is composed with the execution call.
needle='HOOK=guard+needle'
assert needle in p
patch=r"""
s=s.replace("tag=seed+'-near1600'","tag=seed+'-priority1600'")
s=s.replace("def metrics(Y,grad=False):","seedP=pos(z['field'])[:nraw].copy()\ndef metrics(Y,grad=False):")
s=s.replace("fit=P[:nraw]-t.Y;fl=","fit=P[:nraw]-seedP;fl=")
s=s.replace("GG+=2.5*G","GG+=5.0*G")
s=s.replace("+30*contactLoss","+60*contactLoss")
s=s.replace("'fitRMSMm':float(np.sqrt(fl/1000))","'fitRMSMm':float(np.sqrt(fl/1000)),'stockGuideRMSMm':float(np.sqrt(np.sum(mass[:,None]*(P[:nraw]-t.Y)**2)/1000)),'seedMaxMovementMm':float(np.linalg.norm(fit,axis=1).max(initial=0))")
s=s.replace("or q['newVsChart'])","or q['newVsChart'] or q['seedMaxMovementMm']>1.)")
s=s.replace("trust=.2","trust=.1")
"""
p=p.replace(needle,"guard += "+repr(patch)+"\n"+needle)
exec(compile(p,'middle-contact-priority-wrapper','exec'))
