"""Same-source middle high 135 separate chart contact-aware correction;
source owner and soft ray fit retained; unchanged numeric thresholds.
Full exact post-audits independent, no release claim."""
from pathlib import Path
p=Path('research/20261231-1530/middle-guard105-1530.py').read_text().replace("if x['angle']==105)","if x['angle']==135)").replace('middle-separate-a105-h16-1530.json','middle-high-a135-h16-1830.json').replace('boneguard1530','boneguard1830').replace('time.time()-ts>240','time.time()-ts>300')
exec(compile(p,'middle-guard-high1830','exec'))
