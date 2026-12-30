"""Post-process raw fixed-pose candidate by exact strict swept shape locks.
No threshold relaxation. Does not imply new contact or volume pass."""
from pathlib import Path
import numpy as np,json,hashlib,sys
s=Path('work0830/guard-swept-shape0830.py').read_text();exec(s[:s.index('rows=[]')]);D=O/'guard-final';tag=sys.argv[1] if len(sys.argv)>1 else 'interim';ref=np.fromfile(R/f'{k}-groupLift.f32','<f4').reshape(-1,3);Y=np.fromfile(D/f'{tag}.f32','<f4').reshape(-1,3);q=exact(ref);locked=set();history=[]
for step in range(20):
 y=exact(Y);d=[sub(b,a)for a,b in zip(q,y)];changed=np.any(ref!=Y,1);fail=[];stats=[]
 for name,top in [('edge',E),('face',F)]:
  ids=np.flatnonzero(changed[top].any(1));bad=[];un=[]
  for j in ids:
   ii=list(map(int,top[j]));i,k0=ii[:2];u=sub(q[k0],q[i]);du=sub(d[k0],d[i]);ur=sub(x[k0],x[i])
   if name=='edge':p=poly_vec([u,du]);rest=dot(ur,ur)
   else:
    l=ii[2];v=sub(q[l],q[i]);dv=sub(d[l],d[i]);vr=sub(x[l],x[i]);rr=cross(ur,vr);rest=dot(rr,rr);p=poly_vec([cross(u,v),add(cross(du,v),cross(u,dv)),cross(du,dv)])
   b0,b1=single(p,rest)
   if b0==-1 or b1==-1:bad.append(int(j))
   elif b0 or b1:un.append(int(j))
  if bad or un:fail.extend(map(int,np.unique(top[bad+un])))
  stats.append({'kind':name,'affected':len(ids),'violations':bad,'unresolved':un})
 row={'step':step,'changedVertices':int(changed.sum()),'maxMoveMm':float(np.linalg.norm((Y.astype(float)-ref)/.00555,axis=1).max()),'stats':stats};history.append(row);print(step,row['changedVertices'],row['maxMoveMm'],[(z['kind'],len(z['violations']),len(z['unresolved']))for z in stats],flush=True)
 if not fail:break
 ids=np.array(sorted(set(fail)),int);ids=ids[changed[ids]]
 if not len(ids):break
 locked.update(map(int,ids));Y[ids]=ref[ids]
Y.tofile(D/f'{tag}-strict.f32');(D/f'{tag}-strict-receipt.json').write_text(json.dumps({'scope':__doc__,'history':history,'locked':sorted(locked),'candidateSHA':hashlib.sha256(Y.tobytes()).hexdigest(),'releaseReady':False},separators=(',',':')))
