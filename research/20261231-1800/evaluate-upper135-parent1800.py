from pathlib import Path
import sys
sys.argv=[sys.argv[0],'135']
s=Path('research/20261231-1500/evaluate-trap-intermediate1500.py').read_text().replace("'trap-intermediate-'+str(angle)+'-1500'","'trap-ambient-h24-p001-w0-boneguard-neighbor'")
exec(compile(s,'evaluate-upper135-parent','exec'))
