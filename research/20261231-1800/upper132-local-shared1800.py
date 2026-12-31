from pathlib import Path
s=Path('research/20261231-1400/trap-shared-audit1400.py').read_text().replace("(P/'trap-source-partition1400-exact.json.gz')","(Path('../grid1800')/'upper132-local-h6-1800-source1800'/'new-exact.json.gz')").replace("shared1400.json","shared1800.json")
exec(compile(s,'upper132-local-shared','exec'))
