from pathlib import Path
s=Path('research/20261231-1800/evaluate-upper132-local1800.py').read_text().replace('trap-intermediate-132-1500','trap-ambient-h24-p001-w0-boneguard-neighbor')
exec(compile(s,'evaluate-upper135-local','exec'))
