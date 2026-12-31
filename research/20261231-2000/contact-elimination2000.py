"""Prioritize existing LAT/posterior intersection clearance without any
new source-separated parent pairs, material/volume/owner or visible
regression allowance. Start from independently checked endpoint.
Existing exact crossing count, independent full82 and actual rendering
remain separate gates."""
from pathlib import Path
s=Path('research/20261231-1930/deltpost-adaptive1930.py').read_text()
s=s.replace("tag=seed+'-adaptive1930'","tag=seed+'-contact-priority2000'")
s=s.replace("contacts.append(r0)","contacts.append(r0)").replace("GG+=1.0*G","GG+=60.0*G")
# The actual adaptive margin goal still acts as a guard, not a target competing
# with existing contact clearance (it is already independently improved).
s=s.replace("+12*contactLoss+0.01*vis['loss']+.01*cv['loss']+2.e7*ad['loss']","+720*contactLoss+0.02*vis['loss']+.02*cv['loss']+2.e7*ad['loss']")
s=s.replace("+.01*VG+.01*CG+2.e7*AG;","+.02*VG+.02*CG+2.e7*AG;")
s=s.replace("and v['adaptive']['loss']<q['adaptive']['loss']-1e-10 and v['screen']['loss']<=initial['screen']['loss']*1.002","and v['contactProxyLoss']<q['contactProxyLoss']-1e-8 and v['adaptive']['loss']<=initial['adaptive']['loss']+1e-8 and v['screen']['loss']<=initial['screen']['loss']*1.002")
s=s.replace("if (ok and v['adaptive']['nearTarget']==0)or trust<.010","if trust<.010")
s=s.replace("Path('research/20261231-1930/adaptive-scapula-guard1930.py')","Path('research/20261231-1930/adaptive-scapula-guard1930.py')")
exec(compile(s,'prior-contact-priority','exec'))
