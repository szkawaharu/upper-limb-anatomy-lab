from pathlib import Path
s=Path('research/20261231-1530/guard-cpu-sweep1530.py').read_text().replace("middle-separate-a105-h16-1530-ray1-boneguard1530","middle-a105-h4-nulllocal1530").replace("upper+middle-guard","upper+middle-h4").replace("both-guard","both-h4").replace("guard-cpu-sweep1530","h4-cpu-sweep1530")
exec(compile(s,'h4-cpu-sweep','exec'))
