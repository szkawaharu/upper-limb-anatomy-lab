"""Conservative source-ID locks from independent exact contacts and all
bone signed-depth adverse sample witnesses across 90/135/171."""
from pathlib import Path
import numpy as np,json,sys
R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0700/results');tag=sys.argv[1];dest=sys.argv[2]
F=np.fromfile(R/'v60DeltMid-faces.bin','<u4').reshape(-1,3);X=np.fromfile(R/'v60DeltMid-rest.bin','<f4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);sid=np.concatenate([np.repeat(np.arange(len(X))[:,None],3,1),np.c_[E,E[:,0]],F]);lock=set();rows=[]
for a in (90,135,171):
 mode='integrated'if a==135 else 'stock'
 q=json.load(open(O/f'v60DeltMid-{tag}-{a}-bone-delta0700.json'));ss=set()
 for r in q['rows']:ss.update(r.get('worseIDs',[]));ss.update(r.get('newBadSampleIDs',[]))
 if ss:lock.update(map(int,np.unique(sid[sorted(ss)])))
 base=(Path('work0600/results') if a==135 else Path('work0630/results'))/f'exact-stock-{a}-{mode}/receipt.json';b={r['pair'][1]:{tuple(x[:2]):x[3]for x in r['actualHits']}for r in json.load(open(base))['rows']}
 cand=O/f'exact-{tag}-{a}-{mode}/receipt.json';c={r['pair'][1]:{tuple(x[:2]):x[3]for x in r['actualHits']}for r in json.load(open(cand))['rows']};rank={'point':0,'segment':1,'area':2};new=[]
 for k in c:
  for i,j in c[k]:
   if (i,j)in b[k]and rank[c[k][i,j]]<=rank[b[k][i,j]]:continue
   new.append((k,i,j));lock.update(map(int,F[i]))
   if k=='v60DeltMid':lock.update(map(int,F[j]))
 rows.append({'angle':a,'boneWitnesses':len(ss),'newOrWorseContactPairs':new})
print('LOCK',len(lock),[(z['angle'],z['boneWitnesses'],len(z['newOrWorseContactPairs']))for z in rows]);(O/dest).write_text(json.dumps({'sourceTag':tag,'lockedVertexIDs':sorted(lock),'rows':rows},indent=2))
