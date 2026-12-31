from pathlib import Path
s=Path('research/20261231-1630/densenull-h2-evaluate1630.py').read_text().replace("name=tag+'-densenull1630'","name=tag+'-densenull2-1630'").replace('dense-h2-null-project1630.json','densenull2-project1630.json')
exec(compile(s,'densenull2-h2-evaluate','exec'))
