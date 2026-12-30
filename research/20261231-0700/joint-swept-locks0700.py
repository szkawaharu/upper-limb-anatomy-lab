from pathlib import Path
import numpy as np,json,sys
R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0700/results');tag=sys.argv[1];dest=sys.argv[2]
F=np.fromfile(R/'v60DeltMid-faces.bin','<u4').reshape(-1,3);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);lock=set();rows=[]
x=json.load(open(O/f'{tag}-linear-exact-shape0700.json'))
for r in x['rows']:
 a=r['angle'];v=set()
 for k,top in [('edge',E),('face',F)]:
  for i,*_ in r[k]['violations']+r[k]['unresolved']:v.update(map(int,top[i]))
 nshape=len(v);p=json.load(open(O/f'swept-{tag}-{a}/receipt.json'))
 for z in p['rows']:
  for i,j in z['unresolvedPairs']:
   v.update(map(int,F[i]))
   if z['muscle']=='v60DeltMid':v.update(map(int,F[j]))
 lock.update(v);rows.append({'angle':a,'shapeVertexLocks':nshape,'totalVertexLocks':len(v)})
print(tag,'locks',len(lock),rows);(O/dest).write_text(json.dumps({'scope':'Exact fixed-pose linear interpolation strict shape and conservative unresolved contact witnesses.','tag':tag,'lockedVertexIDs':sorted(lock),'rows':rows},indent=2))
