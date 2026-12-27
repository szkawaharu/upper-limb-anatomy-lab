"""Static lat eventlock extended to potential new nonadjacent self contacts.
Open original mesh; no continuity, all-bone or muscle-pair certification."""
from pathlib import Path as P
import json,numpy as np,hashlib,struct,subprocess,sys,types,vtk
O=P('recovery1227-1930/work');code=(O/'lat_eventlock1930.py').read_text()
exec(compile(code[:code.index('rows=[]')],'existing static shape/contact eventlock','exec'))
src2=P('recovery2230/work/chest_cross_disjoint2230.py').read_text();exec(compile(src2[src2.index("mod=P("):src2.index('def envelope')]+src2[src2.index('def broad'):src2.index('def check')],'old independent SAT and broad','exec'))
def pairs(q,cf):
 ij=broad(q,q,q,q,F[cf],F,np.zeros(len(q)),np.zeros(len(q)));ij[:,0]=cf[ij[:,0]];ij=np.unique(np.sort(ij,axis=1),axis=0);same=(F[ij[:,0],:,None]==F[ij[:,1],None,:]).any((1,2));ij=ij[~same]
 hit=set();unc=set()
 for k in range(0,len(ij),4096):
  z=ij[k:k+4096];a=q[F[z[:,0]]];b=q[F[z[:,1]]];bad,_=cert(a,a,b,b,max_depth=0)
  for i in bad:
   pair=tuple(map(int,z[i]));(hit if vtk.vtkTriangle.TrianglesIntersect(*a[i].tolist(),*b[i].tolist())else unc).add(pair)
 return hit,unc,len(ij)
old=json.load((O/'1930-lat-eventlocked-result.json').open())['rows'][-1];pp=O/old['file'];assert H(pp)==old['sha'];q=np.fromfile(pp,'<f4').reshape(-1,3).astype(float)/s
rows=[]
for it in range(5):
 q=(q*s).astype('<f4').astype(float)/s;assert np.array_equal(q[fixed],Q[fixed]);changed=(q!=Q).any(1);cf=np.flatnonzero(changed[F].any(1));rb,ub,nb=pairs(Q,cf);rc,uc,nc=pairs(q,cf);new=rc-rb;unew=uc-ub
 r,v=stats(q);r.update(round=it,affectedFaces=len(cf),baselineHit=len(rb),candidateHit=len(rc),newHits=len(new),removedHits=len(rb-rc),newUnresolved=len(unew),newPairs=sorted(new),newUnresolvedPairs=sorted(unew))
 pp=O/f'1930-lat-selflocked-{it}.f32';(v*s).astype('<f4').tofile(pp);r['file']=pp.name;r['sha']=H(pp);rows.append(r)
 (O/'1930-lat-selflocked-result.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2));print('ROUND',it,r['changedVertices'],r['areaBadAfter'],r['edgeBadAfter'],r['newHits'],r['newUnresolved'],r['newBone'],r['worseBone'],r['worseArea'],r['worseEdge'],flush=True)
 if not new and not unew:break
 badf=np.unique(np.array(list(new|unew),int));lock=np.unique(F[badf]);q[lock]=Q[lock];q,_=eventlock(q,'all')
print('COMPLETE',len(rows),flush=True)
