"""Necessary ray-coverage feasibility from global upper material stretch
bound 2: candidate source point on outward actual bone ray must be within
2*source distance of every retained fixed lattice point. Analytic interval
intersection; source-ray clues not anatomical coverage requirements.
No geometry, source owner or tolerance changes."""
from pathlib import Path
import json,numpy as np
D=Path('../grid1400');G=Path('../grid2200');z=np.load(D/'mid-contact-alpha-polish2130-5.npz');n=z['n'];h=float(z['step']);nodes=np.indices(tuple(n)).reshape(3,-1).T*h+z['lo'];Y=z['field'];owners=np.union1d(z['pinHumerus'],z['pinScapula']);post=z['posteriorFrozenNodes'];release=z['locallyReleasedPosteriorNodes'];fixedsets={'allPosterior':np.union1d(owners,post),'local42Released':np.union1d(owners,np.setdiff1d(post,release)),'ownersOnly':owners}
r=json.load(open('../actual-alpha5-webkit2200/receipt.json'));f=next(q for q in r['frames']if q['yaw']==45 and q['mode']=='candidate');c=f['camera'];view=np.array([np.sin(c['yaw'])*np.cos(c['pitch']),np.sin(c['pitch']),np.cos(c['yaw'])*np.cos(c['pitch'])]);view/=np.linalg.norm(view)
rows=[]
for a in json.load(open(G/'mid-ray-target2200.json'))['rows']:
 x=np.asarray(a['source']);b=np.asarray(a['bonePoint']);item={k:a[k]for k in ['muscle','pixel','bone','source','alongMm','transverseMm']};item['options']={}
 for name,ids in fixedsets.items():
  v=Y[ids]-b;radius=2*np.linalg.norm(nodes[ids]-x,axis=1);t0=v@view;perp2=np.sum(v*v,axis=1)-t0*t0;disc=radius*radius-perp2;bad=disc<0;rt=np.sqrt(np.maximum(disc,0));low=np.maximum(.2,t0-rt);high=t0+rt;start=float(low.max());end=float(high.min());feasible=not bad.any()and start<=end;reason='ok'if feasible else ('sphere misses ray'if bad.any()else'interval conflict')
  item['options'][name]=dict(feasible=feasible,reason=reason,missCount=int(bad.sum()),lower=start,upper=end,maximumSphereMissMm=float(np.max(np.sqrt(np.maximum(perp2,0))-radius,initial=0)),closestLowerNode=int(ids[np.argmax(low)]),closestUpperNode=int(ids[np.argmin(high)]))
 rows.append(item)
summary={}
for k in ['v60DeltMid','v60DeltPost']:
 r=[a for a in rows if a['muscle']==k];summary[k]={n:dict(count=len(r),feasible=sum(a['options'][n]['feasible']for a in r),impossible=sum(not a['options'][n]['feasible']for a in r),maxSphereMiss=max(a['options'][n]['maximumSphereMissMm']for a in r))for n in fixedsets}
q=dict(scope=__doc__,summary=summary,rows=rows,releaseReady=False);(G/'ray-coverage-necessary2200.json').write_text(json.dumps(q,indent=2));print(summary)
