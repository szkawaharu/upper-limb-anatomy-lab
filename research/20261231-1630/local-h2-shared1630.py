from pathlib import Path
s=Path('research/20261231-1430/middle-shared1430.py').read_text()
s=s.replace("P=D/'middle-canonical-partition-h16-p000';stem='middle-canonical-partition1430'","P=Path('../grid1500')/'middle-last-local-h2-1600-source1630';stem='new'").replace("P/(stem+'-exact.json.gz')","P/'new-exact.json.gz'").replace("middle-shared1430.json","local-h2-shared1630.json")
exec(compile(s,'local-h2-shared','exec'))
