from pathlib import Path
s=Path('research/20261231-1630/dense-h2-null-project1630.py').read_text().replace("tag=seed+'-densenull1630'","tag=seed+'-densenull2-1630'").replace('dense-h2-null-project1630.json','densenull2-project1630.json')
exec(compile(s,'densenull2-project','exec'))
