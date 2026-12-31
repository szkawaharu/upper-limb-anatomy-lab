"""Numerical actual135 necessary LP screen for source-separated mixed
parent constraints against actual stock neighboring muscle triangles.
Whole LAT H3 single computational chart, all original true owners
fixed according to each hypothesis separately. Exact source polygon
vertices for selected parents. Stock shape is not anatomically
certified; infeasible chosen axes does not imply physical impossibility,
nor authorize owner changes. No LP geometry saved or accepted."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,importlib.util,itertools,sys
from fractions import Fraction as Q
from functools import lru_cache
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
from scipy.optimize import linprog
H=lambda b:hashlib.sha256(b).hexdigest();R=Path('research/20270101-0830')
sp=importlib.util.spec_from_file_location('m','research/20261231-1000/component-material1000.py');m=importlib.util.module_from_spec(sp);sp.loader.exec_module(m);g=m.p.g;g.grp=np.zeros_like(g.grp);lo,n,node,ix=m.p.grid(0,3,(0,0,0));ledger=json.load(gzip.open(R/'full-lat-mixed-guide0830.json.gz'));assert ledger['sourceSHA']==H(g.X0.tobytes()) and ledger['sourceFaceSHA']==H(g.F.astype('<u4').tobytes());rows=[(r['muscle'],x)for r in ledger['rows']for x in r['rows']]
code=Path('research/20261231-1000/partition16-1000.py').read_text();defs=code[code.index('def add(a,b)'):code.index('# Classification of whole uncut triangles')]+code[code.index('def partitions(pts,poly):'):code.index('start=time.time()\nfor fid,ids')]
env=dict(Q=Q,itertools=itertools,lru_cache=lru_cache,X=g.X0,lo=tuple(Q(float(x))for x in lo),h=Q(3),n=tuple(map(int,n)),S=Q(111,20000));env['hi']=tuple(env['lo'][j]+env['h']*(env['n'][j]-1)for j in range(3));exec(compile(defs,'selected-parent-exact-polygon-cuts','exec'),env)
cache={}
for p in sorted({x['parent']for _,x in rows}):
 v=g.F[p];pts=tuple(env['src'](int(i))for i in v);A=env['area'](*pts);assert any(A);polys=env['partitions'](pts,list(pts));assert polys and all(k is not None for _,k,o in polys);total=(Q(0),Q(0),Q(0));qq=set()
 for poly,k,o in polys:
  for j in range(1,len(poly)-1):total=env['add'](total,env['area'](poly[0],poly[j],poly[j+1]))
  qq.update(poly)
 assert total==A
 src=np.array([[float(v)for v in p]for p in sorted(qq)]);j,w=g.weights(src,lo,n,3.);cache[p]=(j,w)
print('selected parents',len(cache),'mixed pair rows',len(rows),flush=True)
out=[]
for mode in ['fixed','slide']:
 sel=np.ones(len(g.ids),bool)if mode=='fixed'else g.owners!=1;pin=g.ids[sel];own=g.owners[sel];pj,pw=g.weights(g.X[pin],lo,n,3.);want=g.X[pin].copy()
 for k in [1,2]:want[own==k]=g.transform(want[own==k],k,g.rigs[135])
 I=np.unique(np.r_[pj.ravel(),*[x[0].ravel()for x in cache.values()]]);N=3*len(I);j=np.searchsorted(I,pj)*3
 rr=[];cc=[];vv=[];b=[]
 for k in range(3):rr.extend(np.repeat(np.arange(len(pin))+k*len(pin),4));cc.extend((j+k).ravel());vv.extend(pw.ravel());b.extend(want[:,k])
 E=coo_matrix((vv,(rr,cc)),shape=(3*len(pin),N)).tocsr();rr=[];cc=[];vv=[];v=[];i=0;stats={}
 for muscle,x in rows:
  n0=Rotation.from_rotvec(x['transportRotvec']).apply(x['unitSourceAxis']);v0=min(np.array(x['stockPoseMm'])@n0)-min(.02,.1*x['sourceGapMm']);J,W=cache[x['parent']];J=np.searchsorted(I,J)*3;M=len(J);ids=np.arange(i,i+M);rr.extend(np.repeat(ids,12));cc.extend((J[:,:,None]+np.arange(3)[None,None,:]).ravel());vv.extend((W[:,:,None]*n0[None,None,:]).ravel());v.extend(np.full(M,v0));i+=M;stats[muscle]=stats.get(muscle,0)+M
 A=coo_matrix((vv,(rr,cc)),shape=(i,N)).tocsr();print(mode,'variables',N,'pin rows',E.shape[0],'halfspace',i,'nonzero',A.nnz,flush=True)
 ans=linprog(np.zeros(N),A_ub=A,b_ub=v,A_eq=E,b_eq=b,bounds=[(None,None)]*N,method='highs',options={'time_limit':150})
 q=dict(mode=mode,variables=N,pinRows=E.shape[0],halfspaceRows=i,perMuscle=stats,solverStatus=int(ans.status),solverMessage=str(ans.message),success=bool(ans.success))
 if ans.success:q.update(maxPinResidualMm=float(np.abs(E@ans.x-b).max()),maxHalfspaceResidualMm=float((A@ans.x-v).max()))
 out.append(q);print(q,flush=True);(R/'full-lat-mixed-proxy-screen0830.json').write_text(json.dumps(dict(scope=__doc__,sourceGuideSHA=H((R/'full-lat-mixed-guide0830.json.gz').read_bytes()),selectedOriginalParents=len(cache),rows=out,releaseReady=False),indent=2))
