"""Nested H8 refinement of the existing H16 guard field at 105.
Only free nodes are changed, original raw and coarse owner F32 remain
exact. Numerical material screening; no geometry/contact acceptance."""
from pathlib import Path
s=Path('research/20261231-1530/middle-intermediate1530.py').read_text()
insertion="""
# H8 exactly nested in H16 source lattice, evaluate previous field at
# all fine nodes and independently check owner identity. Do not force a
# candidate if grid alignment or material gate fails.
w0=np.load(D/'middle-separate-a105-h16-1530-ray1-boneguard1530.npz')
assert h==8 and float(w0['step'])==16
assert np.all((node.min(0)>=w0['lo']) & (node.max(0)<=w0['lo']+(w0['n']-1)*16))
assert np.all(np.abs((lo-w0['lo'])/8-np.rint((lo-w0['lo'])/8))<1e-12)
ji,wi=g.weights(node,w0['lo'],w0['n'],16.)
warm=np.einsum('ij,ijk->ik',wi,w0['field'][ji])
diff=np.max(np.abs(warm[fixed]-ref[fixed]),initial=0)
print('warm fixed max mm',diff,flush=True);assert diff<1e-10
warm[fixed]=ref[fixed]
assert good(assess(warm))
test(warm,'nested-h16-boneguard',rayweight)
"""
# The wrapper embeds prior chart script as s; insert just before its per-weight fit.
needle="exec(compile(s,'middle-intermediate','exec'))"
# Split insertion by indented lines for loop.
extra="s=s.replace(\"test(Y0,'rigid',rayweight)\",\"test(Y0,'rigid',rayweight)\\n"+'\\n'.join(' '+line for line in insertion.strip().splitlines())+"\")"
# Use repr to safely insert source lines.
patch="s=s.replace(\"test(Y0,'rigid',rayweight)\", "+repr("test(Y0,'rigid',rayweight)\n"+'\n'.join(' '+line for line in insertion.strip().splitlines()))+")\ns=s.replace(\"-h{h:g}-1530'\",\"-h{h:g}-warm1530'\")\n"
exec(compile(s.replace(needle,patch+needle),'nested-middle-wrapper','exec'))
