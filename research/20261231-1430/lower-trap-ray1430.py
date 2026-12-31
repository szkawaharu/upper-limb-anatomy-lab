"""Actual source-supported lower 30/60/90 shoulder ray provenance.
Reuses independent high raster and source ray geometry with each own
measured chart and raw receipt. No anatomy/coverage claim."""
from pathlib import Path
s=Path('research/20261231-1430/high-trap-ray1430.py').read_text().replace("OUT=D/'actual-trap-result'","OUT=D/'actual-trap-lower-result'")
a=s.index("tag='trap-ambient-h24");b=s.index("sp=importlib.util.spec_from_file_location('g'",a)
pre=s[a:b];s=s[:a]+s[b:]
s=s.replace("for ix in [0,15]:","for ix in [0,6,12]:").replace("ix+4","ix+1")
i=s.index(" assert rr['frames'][ix+1]['camera']")
insert=pre.replace("tag='trap-ambient-h24-p001-w0-boneguard-neighbor'","tag=f'trap-sampled-{a}'")
s=s[:i]+''.join(' '+line+'\n' for line in insert.splitlines())+s[i:]
s=s.replace("roi=(315,135,485,263)","roi=(315,135,495,265)").replace("high-ray-{a}","lower-ray-{a}").replace("high-ray1430.json","lower-ray1430.json").replace("high-ray-targets1430.json","lower-ray-targets1430.json")
exec(compile(s,'lower-source-ray','exec'))
