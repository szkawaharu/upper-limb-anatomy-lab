from pathlib import Path
s=Path('research/20261231-1630/combined-crease-null1630.py').read_text().replace("name=tag+'-combined1630'","name=tag+'-combined2-1630'").replace("(tag+'-densenull1630')","(tag+'-densenull2-1630')")
# Replace the imported wrapper too: its projected proof must match local field.
s=s.replace("densenull-h2-evaluate1630.py","densenull2-h2-evaluate1630.py").replace("name=tag+'-densenull1630'","name=tag+'-densenull2-1630'")
# densenull2-h2-evaluate is itself a wrapper; use original combined
# processed source and modify all literal local references deterministically.
p=Path('research/20261231-1630/combined-crease-null1630.py').read_text();old="exec(compile(s,'combined-crease-null','exec'))";exec(compile(p.rsplit(old,1)[0],'combined-prepare','exec'))
s=s.replace("name=tag+'-combined1630'","name=tag+'-combined2-1630'").replace("(tag+'-densenull1630')","(tag+'-densenull2-1630')").replace('dense-h2-null-project1630.json','densenull2-project1630.json')
exec(compile(s,'combined-crease-null2','exec'))
