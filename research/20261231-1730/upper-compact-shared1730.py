from pathlib import Path
s=Path('research/20261231-1400/trap-shared-audit1400.py').read_text().replace("(P/'trap-source-partition1400-exact.json.gz')","(Path('../grid1500')/(mode+'-source')/'new-exact.json.gz')").replace("shared1400.json","shared1730.json")
exec(compile(s,'upper-compact-shared','exec'))
