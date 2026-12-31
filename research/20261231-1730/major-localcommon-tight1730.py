from pathlib import Path
s=Path('research/20261231-1700/major-tight-bone1700.py').read_text()
s=s.replace("exec(compile(s,'major-tight-bone','exec'))","s=s.replace(\"G=Path('../grid1700')\",\"G=Path('../grid1730')\").replace(\"major-tight-bone-'+mode+'-1700.json\",\"major-localcommon-tight-'+mode+'-1730.json\")\nexec(compile(s,'major-localcommon-tight','exec'))")
exec(compile(s,'major-localcommon-wrapper','exec'))
