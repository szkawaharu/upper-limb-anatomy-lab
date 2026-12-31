"""Exact modular rank check of original middle-trapezius owner barycentric
equalities at H16, H12 and H8. No owner reassignment."""
from pathlib import Path
s=Path('research/20261231-1430/middle-owner-rank1430.py').read_text().replace('for h0 in [16,12]:','for h0 in [16,12,8]:').replace('middle-separate-a60-h{h0}-1430-ray0.25.npz','middle-separate-a105-h{h0}-1530-ray0.25.npz').replace("middle-owner-rank1430.json","middle-owner-rank105-1530.json")
exec(compile(s,'middle-owner-rank105','exec'))
