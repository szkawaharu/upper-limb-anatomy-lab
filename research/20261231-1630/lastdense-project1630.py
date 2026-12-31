from pathlib import Path
s=Path('research/20261231-1630/dense-h2-null-project1630.py').read_text().replace("tag=seed+'-densenull1630'","tag=seed+'-lastdense1630'").replace('dense-h2-null-project1630.json','lastdense-project1630.json')
exec(compile(s,'lastdense-project','exec'))
