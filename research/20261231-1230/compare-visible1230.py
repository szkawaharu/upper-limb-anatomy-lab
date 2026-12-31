"""Matched actual WebKit opening proxy compared to previous common
isolated candidate. Only 90-degree stock-equivalent pose and exact
camera/guard controls, no clinical or real-device conclusion."""
from pathlib import Path
base=Path('research/20261231-1200/compare-common-single1200.py').read_text().replace("assert json.load(open(B/'actual-proof.json'))['rawFramesVerified']==14","assert json.load(open(B/'isolated-common-proof1200.json'))['rawFramesVerified']==9")
base=base.replace("f'sequence-{(0 if m==\"fixed\" else 2)if prior else 0}.png'","'sequence-0.png'")
base=base.replace("prior jointnear","prior common").replace("common-map","new contour").replace("common-vs-prior1200.jpg","contour-vs-common1230.jpg").replace("common-visible1200.json","contour-visible1230.json")
exec(compile(base,'actual-contour-visible-1230','exec'))
