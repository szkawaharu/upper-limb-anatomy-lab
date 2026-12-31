from pathlib import Path
p=Path('research/20261231-1630/combined-dense-scap1630.py').read_text();old="exec(compile(s,'combined-dense-scap','exec'))";exec(compile(p.rsplit(old,1)[0],'dense-scap-prepare','exec'))
s=s.replace("name=tag+'-combined-dense-scap1630'","name=tag+'-combined-lastdense1630'").replace("(tag+'-densenull2-1630')","(tag+'-lastdense1630')").replace('densenull2-project1630.json','lastdense-project1630.json')
exec(compile(s,'combined-lastdense','exec'))
