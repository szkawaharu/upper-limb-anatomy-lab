"""CPU front-layer estimate, original H4 guard vs near3 with upperfit.
Not actual rendering or anatomical segmentation."""
from pathlib import Path
s=Path('research/20261231-1530/guard-cpu-sweep1530.py').read_text().replace("middle-separate-a105-h16-1530-ray1-boneguard1530","middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600").replace("upper+middle-guard","upper+middle-near3").replace("both-guard","both-near3").replace("guard-cpu-sweep1530","near3-cpu-sweep1600")
exec(compile(s,'near3-cpu-sweep','exec'))
