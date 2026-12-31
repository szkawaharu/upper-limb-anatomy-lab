"""Trace residual openings after actual coarse free-coverage comparison.
Same original stock source/actual camera and hash-bound measured pose;
separate new source-linked guide, no release claim."""
from pathlib import Path
s=Path('research/20261231-1230/trace-common-visible1230.py').read_text().replace("commonrefine-{m}-h12-p000-w2.5","commoncoarsecover-{m}-h12-p000-w5").replace("Path('../grid1230/ci-common')","Path('../grid1230/ci-contour')").replace("C/m/'isolated-common-proof1200.json'","C/('coarsecover-'+m)/'isolated-common-proof1200.json'").replace("C/mode/(","C/('coarsecover-'+mode)/(").replace("common-visible-correspondence1230.json","residual-contour-correspondence1230.json")
exec(compile(s,'residual-actual-coverage-trace','exec'))
