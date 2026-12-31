"""Select only free nodes incident to remaining adverse bone samples
and their one-ring neighbors. Preserve original owner values, all
material bounds, source ray fit and the exact post-audited conservative
near-separation guard. Not a release."""
from pathlib import Path
p0=Path('research/20261231-1600/middle-bone-finish1600.py').read_text();old="exec(compile(p,'middle-bone-finish-wrapper','exec'))"
exec(compile(p0.rsplit(old,1)[0],'bone-finish-source-prepare','exec'))
extra=r"""
s=s.replace("tag=seed+'-bonefinish1600'","tag=seed+'-bonelocal1600'")
# The local direction function is defined in the transformed LP source.
# Replace only its node selection in the nested code string.
s=s.replace("candidates=np.flatnonzero(norm>1e-12);pick=candidates[np.argsort(-norm[candidates],kind='stable')[:300]];mask=np.zeros(len(norm),bool);mask[pick]=True","picks=[]\n for bone in B:\n  Q,d,f,bc,flag=bone.last;bad=(np.maximum(-d,0)-bone.reserve)>.1;picks.extend(np.unique(jj[bone.ids[bad]][ww[bone.ids[bad]]>1e-12]).tolist())\n pick=np.setdiff1d(np.unique(picks),fixed);mask=np.zeros(len(norm),bool);mask[pick]=True\n if not len(pick):return None,{'reason':'no adverse bone sample free support'}")
"""
p=p.replace('HOOK=guard+needle','guard += '+repr(extra)+'\nHOOK=guard+needle')
exec(compile(p,'middle-bone-local-wrapper','exec'))
