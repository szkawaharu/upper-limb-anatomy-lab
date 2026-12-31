"""Source-ray diagnostic target at 45° newly visible matched shoulder
bone pixels. Only exact original middle/posterior source hit clues;
no assumption of clinical coverage. Quantify actual mapped displacement
and support availability. Tangential visual guide, not an attachment
or collision waiver."""
from pathlib import Path
import json,gzip,numpy as np
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid2200');R=Path('/tmp/stock-component1000');S=.00555
tag='mid-contact-alpha-polish2130-5';z=np.load(D/(tag+'.npz'));Y=z['field'];n=z['n'];lo=z['lo'];h=float(z['step']);N=len(Y);fixed=np.union1d(np.union1d(z['pinHumerus'],z['pinScapula']),z['posteriorFrozenNodes'])
src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')])
r=json.load(open('../actual-alpha5-webkit2200/receipt.json'));f=next(q for q in r['frames']if q['yaw']==45 and q['mode']=='candidate');c=f['camera'];rig=f['bones'];view=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);view/=np.linalg.norm(view)
rows=[]
for a in json.load(gzip.open(G/'source-ray-bone-exposure2200-witnesses.json.gz')):
 m=a['nearestSourceMuscle']
 if not(a['yaw']==45 and a['newComparedToStockBase'] and m and m['muscle'] in ['v60DeltMid','v60DeltPost']):continue
 x=np.asarray(a['sourcePointMm']);ray=np.asarray(a['sourceRayDir']);p=x+ray*m['distanceMm'];j,w=weights(p[None,:],lo,n,h);assert np.min(w)>-1e-10
 v=np.einsum('ij,ijk->ik',w,Y[j])[0];q=rig[a['bone']];rot=Rotation.from_quat(q['q']);bp=rot.apply(x-np.array(q['rest'])/S)+np.array(q['p'])/S;rel=v-bp;along=float(rel@view);orth=rel-along*view;dist=float(np.linalg.norm(orth));goal=bp+view*max(along,.2);d=goal-v;cap=min(1.,2./max(np.linalg.norm(d),1e-12));d*=cap;support=list(map(int,j[0][w[0]>1e-12]));free=[i for i in support if i not in fixed]
 rows.append(dict(muscle=m['muscle'],pixel=a['pixel'],bone=a['bone'],source=p.tolist(),bonePoint=bp.tolist(),current=v.tolist(),alongMm=along,transverseMm=dist,guideDelta=d.tolist(),freeSupport=len(free),allSupport=len(support)))
from collections import Counter
q={'scope':__doc__,'rows':rows,'counts':{}}
for k in ['v60DeltMid','v60DeltPost']:
 rr=[a for a in rows if a['muscle']==k];q['counts'][k]=dict(count=len(rr),free=sum(a['freeSupport']>0 for a in rr),alongPositive=sum(a['alongMm']>0 for a in rr),transverseQuantiles=np.quantile([a['transverseMm']for a in rr],[0,.25,.5,.75,1]).tolist())
(G/'mid-ray-target2200.json').write_text(json.dumps(q,indent=2));print(q['counts'])
