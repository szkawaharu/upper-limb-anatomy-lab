from pathlib import Path
import sys
sys.argv=[sys.argv[0],'125']
s=Path('research/20261231-1500/evaluate-trap-intermediate1500.py').read_text()
exec(compile(s,'evaluate-upper125-parent','exec'))
