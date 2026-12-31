from pathlib import Path
s=Path('research/20261231-1800/evaluate-upper132-local1800.py').read_text().replace('trap-intermediate-132-1500','trap-intermediate-130-1500')
exec(compile(s,'evaluate-upper130-local','exec'))
