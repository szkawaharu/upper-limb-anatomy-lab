from pathlib import Path
s=Path('research/20261231-1800/upper132-local-rational1800.py').read_text().replace('trap-intermediate-132-1500','trap-intermediate-130-1500').replace('upper132-local-h6-base-rational1800','upper130-local-h6-base-rational1800')
exec(compile(s,'upper130-local-rational','exec'))
