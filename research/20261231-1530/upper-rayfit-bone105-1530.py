from pathlib import Path
s=Path('research/20261231-1500/intermediate-boneguard-audit1500.py').read_text().replace("str(angle)+'-1500-boneguard'","str(angle)+'-1500-rayfit1530'").replace("intermediate-boneguard-audit-","intermediate-rayfit-audit-")
exec(compile(s,'upper-rayfit-bone105','exec'))
