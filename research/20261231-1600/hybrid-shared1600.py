from pathlib import Path
s=Path('research/20261231-1430/middle-shared1430.py').read_text()
s=s.replace("P=D/'middle-canonical-partition-h16-p000';stem='middle-canonical-partition1430'","P=Path('../grid1500')/(tag+'-source');stem='new'").replace("P/(stem+'-exact.json.gz')","P/'new-exact.json.gz'").replace("middle-shared1430.json","hybrid-shared1600.json")
exec(compile(s,'hybrid-shared','exec'))
