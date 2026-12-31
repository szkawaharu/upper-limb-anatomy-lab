from pathlib import Path
s=Path('research/20261231-1830/middle-high-tight1830.py').read_text().replace("if x['angle']==135","if x['angle']==171").replace('middle-tight','middle-tight171').replace('angle=135','angle=171')
exec(compile(s,'middle-high-tight171','exec'))
