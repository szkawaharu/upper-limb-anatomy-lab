from pathlib import Path
s=Path('research/20261231-1800/upper132-local-rational1800.py').read_text().replace('trap-intermediate-132-1500','trap-ambient-h24-p001-w0-boneguard-neighbor').replace('upper132-local-h6-base-rational1800','upper135-local-h6-base-rational1800')
exec(compile(s,'upper135-local-rational','exec'))
