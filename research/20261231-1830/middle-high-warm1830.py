"""Source-supported high-angle separate middle-trapezius chart comparison.
All 276 inherited raw scapula owners and 163 virtual coarse points retained.
Actual 135 shoulder gap source rays are soft guides, not anchors. Exclude
source-near targets that violate necessary 0.5–2 distance to owner points.
No lower-threshold or anatomy/release claims."""
from pathlib import Path
s=Path('research/20261231-1430/middle-separate-chart1430.py').read_text()
s=s.replace("t=load('t','research/20261231-1400/trap-grid-screen1400.py');ar=load('ar','research/20261231-1000/component-grid-area1000.py')","""import types,itertools
g=types.SimpleNamespace();z=Path('research/20261231-1000/component-grid1000.py').read_text();env=globals().copy();exec(z[z.index('def weights('):z.index('def locks(')],env);exec(z[z.index('def tetra_edges('):z.index('def metrics(')],env)
for key in ['weights','tetra_edges','graph','J']:setattr(g,key,env[key])
z=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(z[z.index('def met('):z.index('def proj(')],env);ar=types.SimpleNamespace(met=env['met'])""")
s=s.replace("g=t.g;D=t.D;H=t.H;S=t.S;P=", "D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;P=")
s=s.replace("tag=f'middle-separate-a{a}-h{h:g}-1430'","tag=f'middle-high-warm-a{a}-h{h:g}-1830'")
old=s[s.index("rs=json.load(open(D/'lower-all-source1430.json'))"):s.index("lo=np.floor(X.min(0)/h)")]
new="""import gzip
rs=json.load(gzip.open('research/20261231-1830/high-gap-guides1830.json.gz'));assert a==135
witness=[x for x in rs['sourceRayWitnesses']if x['angle']==a and x['nearest'] and x['nearest'][0]==k and x['nearest'][1]<=20]
ray=[x for x in witness if not C[F[x['nearest'][2]]].any()]
assert len(ray)==397 and len(witness)==422
from scipy.spatial.distance import cdist
owners=np.r_[X[C],c[w==1]];ownerDest=tx('scapula',owners)
vmap={}
for x in ray:
 p0=np.array(x['nearest'][3]);dest=tx(x['bone'],p0[None])[0]
 ds=np.linalg.norm(owners-p0,axis=1);dd=np.linalg.norm(ownerDest-dest,axis=1)
 if np.any(dd>2*ds+1.e-8)or np.any(dd<.5*ds-1.e-8):continue
 vmap.setdefault((x['bone'],*np.floor(p0).astype(int)),[]).append(p0)
V=np.array([np.mean(v,axis=0)for _,v in sorted(vmap.items())]);tar=np.array([tx(key[0],p[None])[0]for (key,_),p in zip(sorted(vmap.items()),V)])
assert len(V)>0
assert np.all(cdist(tar,ownerDest)<=2*cdist(V,owners)+1.e-8)and np.all(cdist(tar,ownerDest)>=.5*cdist(V,owners)-1.e-8)
print('source ray rows',len(witness),'free',len(ray),'feasible bins',len(V),flush=True)
"""
s=s.replace(old,new)
s=s.replace("'rayRows':len(ray),'rayBins':len(V)","'nearestSourceRows':len(witness),'rayRows':len(ray),'rayBins':len(V)")
old="Y0=ref.copy();mu=1.e-5"
new="""oldRig=next(x['meta']['bones']['scapula']for x in s['poses']if x['angle']==105)
oldSeed=Path('research/20261231-1530')/('middle-separate-a105-h16-1530-ray1-boneguard1530-compact.npz' if h==16 else 'middle-separate-a105-h8-warm1530-ray3-boneguard1530-boneguard1530-compact.npz')
seed=np.load(oldSeed);assert np.array_equal(seed['lo'],lo)and np.array_equal(seed['n'],n)and np.array_equal(seed['pinScapula'],fixed)
restField=Rotation.from_quat(oldRig['q']).inv().apply(seed['field']-np.array(oldRig['p'])/S)+np.array(oldRig['rest'])/S
Y0=tx('scapula',restField);Y0[fixed]=ref[fixed];mu=1.e-5"""
s=s.replace(old,new).replace("test(Y0,'rigid',rayweight)","test(ref,'rigid',rayweight);test(Y0,'warm105',rayweight)")
# Gradually approach unconstrained fit by additional bounded fractions; material kept strictly.
s=s.replace("for alpha in [.25,.5,.75]","for alpha in [.025,.05,.1,.2,.35,.5,.75]")
exec(compile(s,'middle-high-warm1830','exec'))
