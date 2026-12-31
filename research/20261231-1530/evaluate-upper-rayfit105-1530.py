from pathlib import Path
s=Path('research/20261231-1500/evaluate-trap-intermediate1500.py').read_text().replace("'trap-intermediate-'+str(angle)+'-1500','001'","'trap-intermediate-'+str(angle)+'-1500-rayfit1530','001'")
exec(compile(s,'evaluate-upper105-rayfit','exec'))
