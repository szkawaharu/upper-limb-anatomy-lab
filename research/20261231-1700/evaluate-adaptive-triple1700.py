"""Exact rational three-level compact variant of latest adaptively
rechecked 105-degree middle chart. Preserve literal H4 local cube and
exact owner-null H2 rational field. Independent geometry and contacts."""
from pathlib import Path
p=Path('research/20261231-1630/triple-evaluate1630.py').read_text();old="exec(compile(s,'triple-evaluate','exec'))";exec(compile(p.rsplit(old,1)[0],'triple-prepare','exec'))
s=s.replace('middle-triple-1630-hybrid1600','middle-adaptive-triple-1700-hybrid1600')
s=s.replace("local=np.load(G/(tag+'.npz'));","local=np.load(G/'middle-last-local-h2-1600-lastdense1630-hybrid1600-meta.npz');")
s=s.replace("json.load(open(G/'local-h2-exact-field1600.json'))","json.load(open(Path('../grid1600')/'lastdense-project1630.json'))")
s=s.replace("G/(tag+'-hybrid1600-integers.json')","G/'middle-last-local-h2-1600-lastdense1630-hybrid1600-integers.json'").replace("G/(tag+'-hybrid1600-meta-'+suffix+'.json')","G/('middle-last-local-h2-1600-lastdense1630-hybrid1600-meta-'+suffix+'.json')")
s=s.replace("D/(tag+'-surface1630-part')","D/(tag+'-combined-adaptive1630-part')")
exec(compile(s,'adaptive-triple-evaluate','exec'))
