"""Map all exact newly crossing triangle identities from the rejected
joint candidate to original source support. Quantify retained directional
gain as function of geodesic taper width; no new pins or release approval."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
exec(Path('../../work0900/results/material-admm0900.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work0930/results');OLD=Path('../../work0900/results');name='repair-projected-joint-trust-1.5-relative-0.003-5-960930';q=np.load(OLD/'material-pixel-guard-7-4-0900.npz');raw=orig.copy();raw[q['index']]=q['position'];cur=raw.astype(float)/S
p=OUT/(name+'.npz');q=np.load(p);v=orig.copy();v[q['index']]=q['position'];v=v.astype(float)/S
parts={str(k):Ffull[(labs[Ffull]==k).all(1)]for k in [0,7,8,9,10]};risk=set()
for r in json.load(open(OUT/(name+'-self-sheet0730.json')))['rows']:
 if 'part'in r:
  f=parts[r['part']]
  for k in ['nonadjacent','shared']:
   for a,b in r[k]['addedPairs']:risk.update(f[a]);risk.update(f[b])
 else:
  a,b=[parts[k]for k in r['pair']]
  for i,j in r['addedPairs']:risk.update(a[i]);risk.update(b[j])
for r in json.load(open(OUT/(name+'-contact0900.json')))['rows']:
 for a,b in r['addedPairs']:risk.update(F[a]);risk.update(G[b]+nlat)
for r in json.load(open(OUT/(name+'-stock-neighbors0730.json')))['rows']:
 for a,b in r['addedPairs']:risk.update(Ffull[a])
for r in json.load(open(OUT/(name+'-bone0730.json')))['rows']:
 for k in ['restRelative','priorPoseRelative']:
  for i in r[k].get('violationIDs',[])+r[k].get('unresolvedIDs',[]):risk.update(Ffull[i])
risk=np.array(sorted(risk),int);assert len(risk)>0
E=np.unique(np.sort(Ffull[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);le=N(rest[E[:,1]]-rest[E[:,0]]);a,b=E.T;graph=coo_matrix((np.r_[le,le],(np.r_[a,b],np.r_[b,a])),shape=(len(rest),len(rest))).tocsr();dist=dijkstra(graph,indices=risk,min_only=True)
Q,ar=basis(rest,Ffull);s0=np.linalg.svd(jgrad(cur,Ffull,Q),compute_uv=False);s1=np.linalg.svd(jgrad(v,Ffull,Q),compute_uv=False);bad=lambda a:(a[:,0]>2)|(a[:,1]<.5);b0=bad(s0);b1=bad(s1);fd=dist[Ffull].min(1);rows=[]
for k in [0,7,8,9,10]:
 g=labs[Ffull[:,0]]==k;gain=b0&~b1&g;rows.append({'part':k,'riskVertices':int((labs[risk]==k).sum()),'improvedFaces':int(gain.sum()),'improvedAtLeast':{str(w):int((gain&(fd>=w)).sum())for w in [.5,1,2,4,6,8,12]}})
print('inventory',json.dumps(rows),flush=True);np.savez_compressed(OUT/'joint-risk-inventory0930.npz',risk=risk.astype('<u4'),distance=dist.astype('<f4'))
rec={'scope':'Rejected joint solution, exact collision risk source IDs only. Geodesic taper candidates are unqualified pending all independent exact audits.','candidate':name,'candidateSHA':H(p.read_bytes()),'riskVertices':len(risk),'rows':rows,'variants':[],'releaseReady':False}
for width in [2.,4.,6.]:
 w=np.clip(dist/width,0,1);w=w*w*(3-2*w);d=v-cur;z=cur+d*w[:,None];z[risk]=cur[risk];z[fix]=cur[fix];vf=(z*S).astype('<f4');assert np.array_equal(vf[fix],raw[fix]);ff=vf.astype(float)/S;s=np.linalg.svd(jgrad(ff,Ffull,Q),compute_uv=False);b=bad(s);r={'width':width,'addedDirection':int((b&~b0).sum()),'removedDirection':int((b0&~b).sum()),'edgeBad':int(((N(ff[E[:,1]]-ff[E[:,0]])/le<.5)|(N(ff[E[:,1]]-ff[E[:,0]])/le>2)).sum()),'areaBad':int(((s[:,0]*s[:,1]<.5)|(s[:,0]*s[:,1]>2)).sum()),'maxMoveMm':float(N(ff-cur).max()),'changedNodes':int(np.any(vf!=raw,1).sum())};f=OUT/f'joint-risk-taper-{width:g}0930.npz';ix=np.flatnonzero(np.any(vf!=orig,1));np.savez_compressed(f,index=ix.astype('<u4'),position=vf[ix],latCount=nlat);r.update({'file':f.name,'SHA':H(f.read_bytes())});rec['variants'].append(r);print(r,flush=True)
(OUT/'joint-risk-inventory0930.json').write_text(json.dumps(rec,indent=2))
