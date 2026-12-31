"""Regenerate free source coverage proposal for the remaining actual
coarse-map openings, keeping all source groups and true pins. Empty view
samples remain empty, not a full view clearance claim."""
from pathlib import Path
s=Path('research/20261231-1230/coverage-guide1230.py').read_text().replace("common-visible-correspondence1230.json","residual-contour-correspondence1230.json").replace("commonrefine-{mode}-h12-p000-w2.5","commoncoarsecover-{mode}-h12-p000-w5").replace("coverage-guide1230.json","residual-free-coverage1230.json")
s=s.replace("rows.append({'mode':mode,'view':view,'samples':len(choices)","if not choices:rows.append({'mode':mode,'view':view,'samples':0});continue\n   rows.append({'mode':mode,'view':view,'samples':len(choices)")
exec(compile(s,'residual-free-coverage','exec'))
