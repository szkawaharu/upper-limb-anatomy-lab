"""Screen conservative backtracking on independently rejected wide
multi-view fit, without weakening 0.1 mm source-relative depth gate.
Candidate fields blend same exact frozen owner/support and H2 patch.
Exact material/shape, pair and full bone bound tests still required."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.spatial.transform import Rotation
s=Path('research/20261231-1630/adaptive-bone-surface1630.py').read_text().split("P=D/'middle-last-local-h2-1600-combined-lastdense1630-part'")[0];exec(compile(s,'bone-prep','exec'))
G=Path('../grid1730');br='middle-a105-h4-nulllocal1530-mixed1600-near1600-near1600-near1600-bonelocal1600-patchguard1630-crease1630-dense-scap1630-adaptive1630';wr=br+'-multiviewwide1730';a=np.load(D/(br+'.npz'));b=np.load(D/(wr+'.npz'));gs=Path('research/20261231-1000/component-grid1000.py').read_text();exec(gs[gs.index('def weights('):gs.index('def locks(')])
rw=json.load(open(G/'wide-tight/tight-bone-shoulder-1730.json'));X=np.unique(np.array([v['sourceMm']for o in rw['rows']for v in o['adverseWitnesses']]),axis=0);assert len(X)>0
j,w=weights(X,a['lo'],a['n'],4)
P0=np.einsum('ij,ijk->ik',w,a['field'][j]);P1=np.einsum('ij,ijk->ik',w,b['field'][j]);rigB=rig['scapula'];rot=Rotation.from_quat(rigB['q']);back=lambda v:rot.inv().apply(v-np.array(rigB['p'])/S)+np.array(rigB['rest'])/S
V,F=mesh(bones['scapula']);rows=[]
with nd.Mesh(V,F) as M:
 def dep(x):
  d,_,_,flag,_=M.query(x,threads=1);assert not np.any((flag!=0)&(np.abs(d)>1e-6));return np.maximum(-d,0)
 ref=dep(X)
 for f in [0.,.25,.5,.625,.75,.8,.875,.9,.95,1.]:
  z=dep(back(P0+(P1-P0)*f))-ref;rows.append(dict(fraction=f,maximumExtra=float(z.max()),allBelowPoint1=bool((z<=.1).all())));print(rows[-1],flush=True)
# Choose a conservative backed-off fraction whose measured witnesses
# retain at least half the original witness clearance to 0.1 mm. Full cert checks all other points.
margin=.1-rows[0]['maximumExtra'];assert margin>0;sel=max((r['fraction']for r in rows if r['fraction']<1 and r['maximumExtra']<=.1-.5*margin),default=0.)
assert sel>0;Y=a['field']+(b['field']-a['field'])*sel
assert np.array_equal(Y[a['pinScapula']],a['field'][a['pinScapula']]);keys={k:a[k]for k in a.files if k not in ['field','position']}
name=br+'-multiviewblend1730';np.savez_compressed(D/(name+'.npz'),field=Y,**keys)
rec=dict(scope=__doc__,rows=rows,selected=sel,fieldSHA=hashlib.sha256(Y.tobytes()).hexdigest(),releaseReady=False);(G/'wide-witness-blend1730.json').write_text(json.dumps(rec,indent=2));print(rec)
