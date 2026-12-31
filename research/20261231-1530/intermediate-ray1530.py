"""Actual WebKit shoulder-gap ray witnesses at five intervening poses.
CPU depth and original source-supported ray witnesses are independent
approximations, raw pixel support explicitly recorded. No clinical
coverage requirement or reassigned attachment."""
from pathlib import Path
s=Path('research/20261231-1430/high-trap-ray1430.py').read_text().replace("OUT=D/'actual-trap-result';IMG=OUT","OUT=Path('../grid1500/intermediate-actual');IMG=OUT")
a=s.index("tag='trap-ambient-h24");b=s.index("sp=importlib.util.spec_from_file_location('g'",a)
pre=s[a:b];s=s[:a]+s[b:]
a=s.index("sp=importlib.util.spec_from_file_location('g'");b=s.index("def field(p)",a)
s=s[:a]+"""from types import SimpleNamespace
gs=Path('research/20261231-1000/component-grid1000.py').read_text()
exec(gs[gs.index('def weights('):gs.index('def locks(')])
g=SimpleNamespace(weights=weights)
"""+s[b:]
s=s.replace("for ix in [0,15]:","for ix in [0,2,4,6,8]:").replace("ix+4","ix+1")
i=s.index(" assert rr['frames'][ix+1]['camera']")
insert=pre.replace("tag='trap-ambient-h24-p001-w0-boneguard-neighbor'","tag=f'trap-intermediate-{a}-1500'")
s=s[:i]+''.join(' '+line+'\n' for line in insert.splitlines())+s[i:]
s=s.replace("roi=(315,135,485,263)","roi=(315,135,495,265)").replace("high-ray-{a}","intermediate-ray-{a}").replace("high-ray1430.json","intermediate-ray1530.json").replace("high-ray-targets1430.json","intermediate-ray-targets1530.json")
exec(compile(s,'intermediate-source-ray','exec'))
