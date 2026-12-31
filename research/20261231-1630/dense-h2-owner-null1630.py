"""Exact owner-row nullspace for densely sampled clavicle residuals
in the local H2 patch. Outer cube boundary fixed. Determine whether
strong support locks are necessary at these material points, without
moving or reassigning any actual source owner."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,gzip,math,hashlib
import sympy as sp
D=Path('../grid1400');G=Path('../grid1500');A=Path('../grid1600');R=Path('/tmp/stock-component1000');S=Q(111,20000);tag='middle-last-local-h2-1600';z=np.load(G/(tag+'.npz'));n=tuple(map(int,z['n']));lo=tuple(Q(float(x))for x in z['lo']);hi=tuple(lo[k]+2*(n[k]-1)for k in range(3));stride=[n[1]*n[2],n[2],1];node=np.indices(n).reshape(3,-1).T*2+z['lo'];boundary=np.flatnonzero(((node==node.min(0))|(node==node.max(0))).any(1));boundary=set(map(int,boundary));fixed=set(map(int,z['fixed']))
def inside(p):return all(lo[k]<=p[k]<=hi[k]for k in range(3))
def canon(v):
 a,b,c=[Q(float(x))for x in v];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)
def row(p):
 u=[(p[k]-lo[k])/2 for k in range(3)];cell=[min(n[k]-2,u[k]//1)for k in range(3)];q=[u[k]-cell[k]for k in range(3)];assert all(0<=x<=1 for x in q);order=sorted(range(3),key=lambda k:-q[k]);a,b,c=[q[k]for k in order];w=[1-a,a-b,b-c,c];ids=[(cell[0]*n[1]+cell[1])*n[2]+cell[2]]
 for k in order:ids.append(ids[-1]+stride[k])
 return {i:w for i,w in zip(ids,w)if w}
raw=np.fromfile(D/'middle-canonical1430/rawAtlas.f64','<f8').reshape(-1,3);P=D/'neighbor-raw1430';parent=np.fromfile(P/'v59TrapMiddle-parent.bin','<u4');sr=json.load(open(R/'receipt.json'));r=next(x for x in sr['source']if x['id']=='v59TrapMiddle');w=np.fromfile(R/'reference'/r['files']['weights']['name'],'<f4');c=np.fromfile(R/'reference'/r['files']['rest']['name'],'<f4').reshape(-1,3)
ownerPts=[canon(v)for v in raw[w[parent]==1]]+[tuple(Q(float(x))/S for x in v)for v in c[w==1]];rows=[row(p)for p in ownerPts if inside(p)];assert len(rows)==139
support=sorted(set().union(*(set(r)for r in rows))-boundary);assert set(support)<=fixed
M=sp.Matrix([[sp.Rational(o.get(i,0))for i in support]for o in rows]);null=M.nullspace();print('owner matrix',M.shape,'nullity',len(null),flush=True)
# Reconstruct exact stored child vertices/edge midpoints/centroids.
O=G/(tag+'-source1630');a=np.load(O/'source.npz');F=a['faces'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);coords=[canon(v)for v in raw]+[tuple(Q(x)for x in q)for q in json.loads(gzip.decompress((O/'new-exact.json.gz').read_bytes()))]
z0=np.load(A/'dense-h2-clavicle-patchguard-H2.npz');out=[]
for idx,p0,dep in zip(z0['adverse'],z0['sourceMm'],z0['extraMm']):
 i=int(idx)
 if i<len(coords):p=coords[i]
 else:
  e=E[i-len(coords)]if i<len(coords)+len(E)else F[i-len(coords)-len(E)];p=tuple(sum(coords[j][k]for j in e)/len(e)for k in range(3))
 assert np.max(np.abs(np.array(list(map(float,p)))-p0))<1e-12
 rr=row(p);free=sum(v for i,v in rr.items()if i not in fixed)
 if free:continue
 rowvec=sp.Matrix([[sp.Rational(rr.get(i,0))for i in support]]);resp=[(rowvec*v)[0]for v in null];out.append(dict(index=i,extraMm=float(dep),sourceMm=p0.tolist(),exactFreeWeight=str(free),hasOwnerNullResponse=any(resp),maxNullResponse=str(max(map(abs,resp),default=0))))
basis=[{str(i):str(v[j])for j,i in enumerate(support)if v[j]}for v in null]
rec=dict(scope=__doc__,ownerRows=len(rows),nonBoundarySupport=len(support),rank=len(support)-len(null),nullity=len(null),boundaryNodes=len(boundary),fixedAdverse=len(out),withNullResponse=sum(x['hasOwnerNullResponse']for x in out),witnesses=out,exactBasis=basis,releaseReady=False);(A/'dense-h2-owner-null1630.json').write_text(json.dumps(rec,indent=2));print({k:v for k,v in rec.items()if k not in ['exactBasis','witnesses']},flush=True)
