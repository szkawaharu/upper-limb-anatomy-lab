"""Independent exact necessary stock-neighbor and native intergroup source
parent contact classification on actual split-decoded mixed layout."""
from pathlib import Path
import sys,json
P=Path('research/20261231-1000');target=Path(sys.argv[1]);mode=sys.argv[2];label=target.name
src=(P/'necessary-contact-aware1000.py').read_text().replace("D=B/f'part90-contact-{m}'","D=target")
sys.argv=[sys.argv[0],mode];exec(compile(src,'independent-necessary-contact','exec'),{'target':target})
src=(P/'intergroup-witness1000.py').read_text().replace("D=B/(f'part90-{m}'if variant=='original'else f'part90-contact-{m}')","D=target")
sys.argv=[sys.argv[0],mode,label];exec(compile(src,'independent-intergroup','exec'),{'target':target})
