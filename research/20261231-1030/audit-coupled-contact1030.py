"""Independent exact necessary native/three neighbor witnesses, optionally
complete intergroup audit for a source-conforming diagnostic candidate."""
from pathlib import Path
import sys,json
P=Path('research/20261231-1000');D=Path('../grid1000/coupled1030');label=sys.argv[1]
a=json.load(open(D/(label+'.json')));m=a['mode'];p=D/(label+'-part')
src=(P/'necessary-contact-aware1000.py').read_text();src=src.replace("D=B/f'part90-contact-{m}'","D=target")
sys.argv=[sys.argv[0],m];exec(compile(src,'independent-necessary-contact1000','exec'),{'target':p})
if '--full' in sys.argv:pass
# Full source-separated intergroup classification; independent exact test.
src=(P/'intergroup-witness1000.py').read_text();src=src.replace("D=B/(f'part90-{m}'if variant=='original'else f'part90-contact-{m}')","D=target")
sys.argv=[sys.argv[0],m,label];exec(compile(src,'independent-intergroup1000','exec'),{'target':p})
