"""Refresh original immutable 45-degree source-ray guide points against
the verified remaining actual bone-pixel mask, then sample a new
source-relative bone-depth path. Keep prior source/owner and stock
relative exposure scope; do not treat a ray as mandated anatomical cover."""
from pathlib import Path
import json,gzip,numpy as np,sys
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid2330');R=Path('/tmp/stock-component1000');S=.00555
tag=sys.argv[1];A=Path(sys.argv[2]);O=Path(sys.argv[3]);z=np.load(D/(tag+'.npz'));Y=z['field'];n=z['n'];lo=z['lo'];h=float(z['step']);owners=np.union1d(z['pinHumerus'],z['pinScapula'])
q=json.load(open(A/'source-attribution2300.json'));actual=json.load(open(O/'receipt.json'));assert actual['complete'] and len(actual['frames'])>=11
prior=json.load(open('../grid2200/ray-safe-guide10mm2200.json'))['rows'];src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')])
f=next(q for q in actual['frames']if q['yaw']==45 and q['mode']=='candidate');c=f['camera'];view=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);view/=np.linalg.norm(view)
rows=[];skipped=[]
for a in q['priorGuideVisibility']:
 p=prior[a['index']];assert p['pixel']==a['pixel'] and p['muscle']==a['muscle']
 if not(a['afterMatched'] or a['afterNearbyMatched']):skipped.append(a);continue
 X=np.asarray(p['source']);B=np.asarray(p['bonePoint']);j,w=weights(X[None,:],lo,n,h);v=np.einsum('ij,ijk->ik',w,Y[j])[0];rel=v-B;along=float(rel@view);d=rel-along*view;goal=B+view*max(along,.2);delta=goal-v;delta*=min(1.,10./max(np.linalg.norm(delta),1e-12));support=j[0][w[0]>1e-12]
 rows.append(dict(muscle=p['muscle'],pixel=p['pixel'],bone=p['bone'],source=X.tolist(),bonePoint=B.tolist(),current=v.tolist(),alongMm=along,transverseMm=float(np.linalg.norm(d)),guideDelta=delta.tolist(),visibilityWeight=1.0 if a['afterMatched'] else .25,matchedNow=a['afterMatched'],nearbyPixels=a['afterNearbyMatched'],freeSupport=int(np.sum(~np.isin(support,owners))),allSupport=len(support)))
assert rows
out=dict(scope=__doc__,candidate=tag,tuple='original source guide rays only',actualCamera=c,rows=rows,skipped=skipped,releaseReady=False)
(G/'refreshed-guide-target2330.json').write_text(json.dumps(out,indent=2));print('refreshed',len(rows),'skipped',len(skipped))
# Reuse previously verified all82 numerical path sampler, with current
# mapped guide coordinates and actual camera; it is a guide, not a safe map.
s=Path('research/20261231-2200/ray-safe-guide10mm2200.py').read_text().replace("G=Path('../grid2200')","G=Path('../grid2330')").replace("G/'mid-ray-target2200.json'","G/'refreshed-guide-target2330.json'").replace("open('../actual-alpha5-webkit2200/receipt.json')",f"open({str(O/'receipt.json')!r})").replace("G/'ray-safe-guide10mm2200.json'","G/'refreshed-guide-safe2330.json'")
exec(compile(s,'refreshed-bone-guard','exec'))
p=G/'refreshed-guide-safe2330.json';safe=json.load(open(p));safe.update(candidate=tag,sourceTarget='refreshed-guide-target2330.json',skipped=skipped);p.write_text(json.dumps(safe,indent=2))
