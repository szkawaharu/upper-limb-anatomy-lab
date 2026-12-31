"""Exact source-separated parent classification for every broad self
candidate in the encoded common-map mesh, not only distinct groups.
Preserve source parent adjacency/contact semantics. Also sample 3 known
stock neighbors as necessary witnesses, not full neighbor qualification.
Global ideal-map monotonic certification is separate from encoded contact."""
from pathlib import Path
import sys,json
P=Path('research/20261231-1000');target=Path(sys.argv[1]);mode=sys.argv[2];label=target.name
s=(P/'necessary-contact-aware1000.py').read_text().replace("D=B/f'part90-contact-{m}'","D=target")
sys.argv=[sys.argv[0],mode];exec(compile(s,'necessary-common-contact','exec'),{'target':target})
s=(P/'intergroup-witness1000.py').read_text().replace("D=B/(f'part90-{m}'if variant=='original'else f'part90-contact-{m}')","D=target").replace("p0=pairs[part[pairs[:,0]]!=part[pairs[:,1]]]","p0=pairs").replace("D/'intergroup-witness.json.gz'","D/'all-source-self-witness1200.json.gz'")
assert "p0=pairs\n" in s
sys.argv=[sys.argv[0],mode,label];exec(compile(s,'full-common-source-self','exec'),{'target':target})
