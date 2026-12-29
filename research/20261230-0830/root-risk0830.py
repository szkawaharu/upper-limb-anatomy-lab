"""Collect actual newly crossing source identities, not aggregate counts.
Risk vertices are computational guards at original baseline positions only;
original anatomical pin semantics untouched."""
import json,numpy as np,sys
from pathlib import Path
D=Path('../../work0830/results');R=Path('research');P=Path('/tmp/native-lat-field0200');F=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);lab=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];parts={str(k):F[(lab[F]==k).all(1)]for k in [0,7,8,9]};nlat=len(lab);G=np.load('../results/serratus-native-repaired-870700.npz')['faces'];parts['10']=G+nlat;allf=np.r_[F,G+nlat]
tag=sys.argv[1];risks=set();rs=[]
def add(source,idx):
 z=set(np.asarray(idx).ravel().tolist());rs.append({'source':source,'count':len(z)});risks.update(z)
for r in json.load(open(D/'root-contact0830.json'))['rows']:
 if r['file']!=tag+'.npz':continue
 a=np.array(r['addedPairs'],int).reshape(-1,2)
 if len(a):add('lat-serr',np.r_[F[a[:,0]].ravel(),(G[a[:,1]]+nlat).ravel()])
for r in json.load(open(D/(tag+'-stock-neighbors0730.json')))['rows']:
 a=np.array(r['addedPairs'],int).reshape(-1,2)
 if len(a):add(r['muscle'],allf[a[:,0]])
for r in json.load(open(D/(tag+'-self-sheet0730.json')))['rows']:
 if 'part'in r:
  for group in ['nonadjacent','shared']:
   a=np.array(r[group]['addedPairs'],int).reshape(-1,2)
   if len(a):add('self-'+r['part']+'-'+group,parts[r['part']][a])
 else:
  a=np.array(r['addedPairs'],int).reshape(-1,2)
  if len(a):add('internal-'+str(r['pair']),np.r_[parts[r['pair'][0]][a[:,0]].ravel(),parts[r['pair'][1]][a[:,1]].ravel()])
for r in json.load(open(D/(tag+'-bone0730.json')))['rows']:
 for key in ['restRelative','priorPoseRelative']:
  a=r[key].get('violationIDs',[])+r[key].get('unresolvedIDs',[])
  if a:add(r['bone']+'-'+key,allf[a])
risk=np.array(sorted(risks),int);np.savez_compressed(D/(tag+'-risk0830.npz'),risk=risk);print(json.dumps({'tag':tag,'sources':rs,'allRisk':len(risk),'sheet7Risk':int((lab[risk[risk<nlat]]==7).sum())},indent=2));(D/(tag+'-risk0830.json')).write_text(json.dumps({'tag':tag,'sources':rs,'allRisk':len(risk),'sheet7Risk':int((lab[risk[risk<nlat]]==7).sum())},indent=2))
