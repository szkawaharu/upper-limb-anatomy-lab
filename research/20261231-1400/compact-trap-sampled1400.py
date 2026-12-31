"""Exact coefficient recovery of four additional sampled high-chart-based
upper-trap fields. 135/171 reuse the identical prior high field, no
duplicate payload or continuous motion claim."""
from pathlib import Path
s=Path('research/20261231-1400/compact-trap-ambient1400.py').read_text()
s=s.replace("labels=['trap-ambient-h24-p001-w0','traphom-h16-p100','traphom-h12-p000','trap-ambient-h24-p001-w0-boneguard','trap-ambient-h24-p001-w0-boneguard-neighbor']","labels=['trap-sampled-0','trap-sampled-30','trap-sampled-60','trap-sampled-90']").replace('trap-ambient-recovery1400','trap-sampled-recovery1400').replace('all five original source-bound','all four additional original source-bound')
exec(compile(s,'sampled-trap-recovery','exec'))
