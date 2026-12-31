"""Exact pair audit for new middle guard and upper rayfit, 105 pose."""
from pathlib import Path
s=Path('research/20261231-1430/middle-contact1430.py').read_text().replace("D/'trap-sampled-60-part'","D/'trap-intermediate-105-1500-rayfit1530-part'").replace("'angle':60","'angle':105")
exec(compile(s,'middle-contact105','exec'))
