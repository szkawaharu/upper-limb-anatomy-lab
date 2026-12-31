"""H8/H4/H2 nested exact chart variant. Preserve every literal global H4
node in the existing local H2 cube (to keep its exact dyadic boundary).
Use exact H8 interpolants only at unchanged coarse-compatible nodes
outside the protected cube. This is a separate candidate with tiny
rounding differences; recertify and independently audit contact."""
from pathlib import Path
s=Path('research/20261231-1600/hybrid-field1600.py').read_text()
n="patch=np.flatnonzero(np.any(warm!=z['field'],axis=1));br="
r="local=np.load(G/'middle-last-local-h2-1600.npz');protected=((node>=local['lo'])&(node<=local['lo']+(local['n']-1)*2)).all(1);assert protected.sum()==216;patch=np.flatnonzero(np.any(warm!=z['field'],axis=1)|protected);br="
assert n in s
s=s.replace(n,r)
exec(compile(s,'triple-field','exec'))
