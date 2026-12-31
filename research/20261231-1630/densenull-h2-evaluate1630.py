"""Evaluate rational exact-owner local H2 correction on the same
conforming source partition, with unchanged original global H4."""
from pathlib import Path
s=Path('research/20261231-1630/local-h2-evaluate1630.py').read_text()
s=s.replace("name=tag+'-surface1630'","name=tag+'-densenull1630'")
s=s.replace("local=np.load(G/(tag+'.npz'));","local=np.load(G/(name+'-hybrid1600-meta.npz'));")
s=s.replace("json.load(open(G/'local-h2-exact-field1600.json'))","json.load(open(Path('../grid1600')/'dense-h2-null-project1630.json'))")
s=s.replace("G/(tag+'-hybrid1600-integers.json')","G/(name+'-hybrid1600-integers.json')").replace("G/(tag+'-hybrid1600-meta-'+suffix+'.json')","G/(name+'-hybrid1600-meta-'+suffix+'.json')")
exec(compile(s,'densenull-h2-evaluate','exec'))
