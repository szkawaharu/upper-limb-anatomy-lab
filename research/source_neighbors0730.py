"""Compare verified original static source cuff and critical surrounding original atlas muscles, not stock pose/cluster geometry."""
from pathlib import Path as P
import numpy as np,json,hashlib,vtk
from vtk.util.numpy_support import vtk_to_numpy
D=P('recovery1229-0730');AT=P('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555
src=P('recovery1229-0700/procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'exact pair helper','exec'))
atlas={'v60DeltPost':('FMA34684','c83b8831ee7355be09be6b7f4be8a12ac3c54090'),'v60DeltMid':('FMA34682','3669417a9537db905fb61a79f4d18f54f969a0f4'),'v59TrapLower':('FMA33581','f5b6539ecf7af3bfa76a438d25998195db27edc5'),'v59TrapMiddle':('FMA33584','2b901e2774cb088a7c4f08a0c6e21f78bb378b3f'),'v59Lat':('FMA13358','4cce6b7544a518669e80bd6f03ac29cfdb7f5d1d'),'v58RhomboidMajor':('FMA13381','48564c9cbd6ecd90d47ac67d83072a470e2c2c6f'),'v58Subscap':('FMA13414','49df9a2882de59b908ed8a8f7a1edee6589f941b')}
def read(n,id,oid):
 p=AT/(id+'.stl');raw=p.read_bytes();assert hashlib.sha1(f'blob {len(raw)}\0'.encode()+raw).hexdigest()==oid
 r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();a=vtk_to_numpy(r.GetOutput().GetPoints().GetData()).astype(float);f=vtk_to_numpy(r.GetOutput().GetPolys().GetData()).reshape(-1,4)[:,1:].astype(int)
 return np.c_[-(a[:,0]+14),1.70/s+a[:,2]-1341,a[:,1]+72+.08/s],f
B={n:read(n,id,oid)for n,(id,oid)in atlas.items()}
def area(A):
 return norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]))/2
rows=[]
for name in ['supraspinatus','infraspinatus','teresMinor','teresMajor']:
 z=np.load(D/f'{name}-source.npz');X=z['source'];F=z['faces'];r={'name':name,'rows':[]}
 for n,(V,G)in B.items():
  if n=='v59Lat'and name=='supraspinatus':continue
  if not (((X.min(0)<=V.max(0))&(V.min(0)<=X.max(0))).all()):continue
  A=X[F];B1=V[G];h,u,a=enumerate_pairs(A,B1);i=np.array(sorted({i for i,j in h}),dtype=int);j=np.array(sorted({j for i,j in h}),dtype=int)
  a={'neighbor':n,'sourcePairs':len(h),'sourceUnresolved':len(u),'sourceTargetFaceArea':float(area(A[i]).sum()),'sourceNeighborFaceArea':float(area(B1[j]).sum()),'sourceTargetFaces':len(i),'sourceNeighborFaces':len(j),'sourcePairsExact':sorted(h),'sourceUnresolvedExact':sorted(u)}
  r['rows'].append(a);print(name,n,len(h),len(u),a['sourceTargetFaceArea'],a['sourceNeighborFaceArea'],flush=True)
 rows.append(r);(D/'source-neighbor-static.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
