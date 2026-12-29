"""Exact archive replay of 25–90° segments. Each original per-segment
NPZ SHA is checked, but no unnecessary 0–35, 0–45,… full concatenation:
the original initial() depends only on identical previous endpoint.
Full archived 80–90 SHA and overlap with separately decoded 87–90 remain gates."""
from replay_p90_extension0500 import *
import shutil,gc
D=P('../repo/research/20261230-0500');T=P('recovery1226-1730/work');prev=P('recovery1400/work/1400-p90-trap-0-25-joined.npz')
assert H(prev)=='acc570ac62491249665b175e2f72ab93df9abd4684d5f8919045f82dd263bbb3'
o=P('recovery1430/work');i=initial(25,35,prev,o/'1430-p90-trap-25-35-initial.npz',J(o/'1430-p90-affine049-replay.json')['initialSHA']);prev=affine(i,o/'1430-p90-affine049-replay.json',o/'1430-p90-affine049-replay-weights.npz',o/'1430-p90-trap-25-35-affine049-corrected.npz')
for t,lo,hi,o,changes in [('1500',35,45,P('recovery1500/work'),['local-shape','midface']),('1600',45,50,P('recovery1226-1600/work'),['local-shape']),('1630',50,60,P('recovery1226-1630/work'),['seed-shape','residual-shape']),('1730',60,70,T,['seed-shape'])]:
 h=f'{t}-p90-trap-{lo}-{hi}';m=o/f'{t}-p90-affine-raw-replay.json';i=initial(lo,hi,prev,o/f'{h}-initial.npz',J(m)['initialSHA']);f=affine(i,m,o/f'{t}-p90-affine-raw-weights.npz',o/f'{h}-affine-raw.npz')
 for c in changes:f=delta(f,o/f'{h}-{c}-delta.npz',o/f'{h}-{c}.npz')
 if t=='1600':f=delta(f,o/f'{h}-shared-repair-v2-delta.npz',o/f'{h}-shared-repair-v2.npz')
 if t=='1630':
  f=delta(f,o/'1630-p90-trunk-arc-delta.npz',o/'1630-p90-trunk-arc.npz');u=P('recovery1226-1700/work');f=delta(f,u/'1700-p90-trap-allfree-lp-delta.npz',u/'1700-p90-trap-allfree-lp.npz')
 prev=f;gc.collect()
O=T/'next80';O.mkdir(parents=True,exist_ok=True)
p=O/'1730-p90-trap-70-80-initial.npz';m=O/'1730-p90-affine-raw-replay.json';r=J(m);initial(70,80,prev,p,r['initialSHA'])
w=O/'1730-p90-affine-raw-weights.npz';shutil.copyfile(D/w.name,w);assert H(w)==r['weightsSHA'];f=affine(p,m,w,O/'1730-p90-trap-70-80-affine-raw.npz')
f=delta(f,O/'1730-p90-trap-70-80-sequential-delta.npz',O/'1730-p90-trap-70-80-sequential.npz');f=delta(f,O/'1730-p90-trap-70-80-smallface-delta.npz',O/'1730-p90-trap-70-80-smallface.npz')
U=P('recovery1226-1830/work/next90');U.mkdir(parents=True,exist_ok=True);p=U/'1830-p90-trap-80-90-initial.npz'
initial(80,90,f,p,'0485af6b8932f32a293d39180a4b0b28313b8ad297a0ed87b6063692e7471ef7')
q=delta(p,D/'p90-80-90-original-localdelta0500.npz',U/'1830-p90-trap-80-90-smallface.npz');assert H(q)=='5b598ebba68affab46d97c9d1a20c18c8700a26d4179715024155a1d22cee8d0'
orig=np.load(q);native=np.load('/tmp/dual-trap0500/native-trap-p90-87-90-exact.npz');select=orig['anglesDeg']>=87
assert np.array_equal(orig['anglesDeg'][select],native['anglesDeg'])and np.array_equal(orig['nodesWorldFloat32'][select],native['nodesWorldFloat32']);print('Exact archived 80–90 source recovered and all 97 overlapping high frames verified.',flush=True)
