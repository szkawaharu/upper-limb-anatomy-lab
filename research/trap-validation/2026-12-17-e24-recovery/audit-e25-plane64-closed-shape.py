"""Independent volume, calibrated bone depth and swept self-crossing audit for one edge."""
from concurrent.futures import ProcessPoolExecutor
from hashlib import sha256
from pathlib import Path
import json,os,runpy,sys,numpy as np
sys.path[:0]=['../../midrange-audit','../../local-geometry-deps','../../midrange-audit/visual-local']
from material_pose import boundary_targets
from continuous_bone_triangle_depth import screen_triangle_depth
from cached_shared_surface import topology,audit_from_topology
from cached_nonadjacent_surface import topology_over_sequence,audit_cached_nonadjacent
H=lambda p:sha256(Path(p).read_bytes()).hexdigest()
read=lambda p:json.loads(Path(p).read_text())
out=Path('e25-plane64-candidate')
audit=out/'independent';audit.mkdir(exist_ok=True)
receipt=read(out/'volume.json'); rigPath=Path('e25-plane64-rig-preparation.json'); rig=read(rigPath)
path=out/'path.npz'
assert receipt['pathSha256']==H(path) and receipt['rigSha256']==H(rigPath) and rig['plane']==64
cage=Path('../../midrange-audit/visual-local/test-results/pilot/reference/cage.npz')
assert H(cage)=='e42a0db7fb3613d57811af8825e56440053ce185ef61beaf99a3759fabfb8378'
seed=Path('e24-plane64-candidate/path.npz')
assert H(seed)==receipt['inputSeedSha256']=='f5b8bdeebf504c80c914dea7f2d04f4df661ceb914e56c10681dcc1b155c70ed'
checked=read('e24-plane64-candidate/independent/summary.json')
assert checked['pathSha256']==H(seed) and checked['allThreeGeometryChecksPassed']
with np.load(path) as z,np.load(cage) as c,np.load(seed) as s:
 X=z['nodes'];A=z['axes'];F=z['sourceFaces'];R=c['sourcePoints'];T=c['tets'];C=c['classes'][:len(R)];world=c['centerWorld'];scale=float(c['worldUnitsPerMm'])
 base=s['nodes'][-1];assert s['axes'][-1]==24
 assert sha256(base.tobytes()).hexdigest()=='a070a6c274a71bc5de60912f73a7eb8fa18d9e13be79e1b17f275db99c7b185c'
 assert np.array_equal(base,X[0]) and np.array_equal(F,c['sourceFaces']) and len(X)==33 and len(T)==80265
 assert A.tolist()==np.linspace(24,25,33).tolist()
fixed=np.flatnonzero(C>=0);assert len(fixed)==10616
bs={bone:[v for v in rig['rows'] if v['bone']==bone and 24<=v['lo']<v['hi']<=25] for bone in ('clavicle','scapula')}
assert all([(r['lo'],r['hi']) for r in v]==list(zip(A[:-1],A[1:])) for v in bs.values())
trunk=dict(q=[0,0,0,1],p=[0]*3,rest=[0]*3)
det=lambda a,b,c:np.einsum('ij,ij->i',a,np.cross(b,c))
ed=lambda x:tuple(x[T[:,k]]-x[T[:,0]] for k in (1,2,3))
D=det(*ed(R));assert D.min()>0
volume=[]; interpolatedAnchorErrorMm=[]
for i,(x,y) in enumerate(zip(X,X[1:])):
 u,v,w=ed(x);a,b,c=ed(y-x)
 # Exact determinant cubic: independent numerical extrema (not solver's Bernstein subdivision).
 A0=np.asarray(det(u,v,w)/D,dtype=np.longdouble)
 A1=np.asarray((det(a,v,w)+det(u,b,w)+det(u,v,c))/D,dtype=np.longdouble)
 A2=np.asarray((det(a,b,w)+det(a,v,c)+det(u,b,c))/D,dtype=np.longdouble)
 A3=np.asarray(det(a,b,c)/D,dtype=np.longdouble)
 B0,B1,B2=A1,2*A2,3*A3
 disc=B1*B1-4*B2*B0
 q=-.5*(B1+np.copysign(np.sqrt(np.maximum(disc,0)),B1))
 zeros=np.full(len(T),np.nan,dtype=np.longdouble)
 div=lambda v,d:np.divide(v,d,out=zeros.copy(),where=d!=0)
 roots=np.stack((np.where(disc>=0,div(q,B2),np.nan),np.where(disc>=0,div(B0,q),np.nan),np.where(B2==0,div(-B0,B1),np.nan)))
 p=lambda t:A0+t*(A1+t*(A2+t*A3))
 rr=np.where((roots>=0)&(roots<=1),roots,0)
 vals=np.concatenate((p(rr),p(np.ones((1,len(T)))),A0[None,:]),axis=0)
 np.testing.assert_allclose(p(.37),det(*ed(x+.37*(y-x)))/D,rtol=0,atol=1e-9)
 lo=float(vals.min()-1e-9);hi=float(vals.max()+1e-9)
 assert lo>=.95 and hi<=1.05,(i,lo,hi)
 r=bs['clavicle'][i]
 for z,k in [(x,'first'),(y,'last')]:
  np.testing.assert_array_equal(z[fixed],boundary_targets(R,fixed,C,dict(a=trunk,b=r[k]),world,scale))
 # Trunk anchors do not move. For clavicular anchors the same analytic derivative
 # envelope scales by the largest rest-distance to the joint, rather than assuming a surface radius.
 ixs=fixed[C[fixed]==1]
 radius=float(np.linalg.norm((world+scale*x[ixs])-np.asarray(r['first']['p']),axis=1).max()/scale)
 # The rigid rotation and chord interpolation contribute a quadratic remainder; max(1,ratio) safely bounds both.
 interpolatedAnchorErrorMm.append(r['pointBoundMm']*max(1.,radius/r['radiusMm'])+1e-8)
 volume.append([lo,hi])
def rounding(x):
 w=np.abs(x*scale+world).reshape(-1,3).max(0)
 return float(np.linalg.norm(np.spacing(np.nextafter(w.astype('<f4'),np.float32(np.inf))).astype('f8')/2)/scale)
assert rounding(R)+rounding(X)<=.00005
proof=dict(scope='Independent computed cubic extrema of all material volumes, exact fixed attachments at each knot and explicit interpolation error envelope. No whole-range, device or release acceptance.',pathSha256=H(path),axis=[24,25],plane=64,volumeIntervals=32,tetrahedra=80265,bounds=[min(x[0] for x in volume),max(x[1] for x in volume)],endpointAttachments=len(fixed),continuousAnchorInterpolationEnvelopeMm=max(interpolatedAnchorErrorMm),shellFloat32ReserveMm=.00005,releaseEligible=False)
(audit/'volume.json').write_text(json.dumps(proof,indent=2)+'\n')
if '--volume-only' in sys.argv:print(json.dumps(proof));sys.exit(0)
local=runpy.run_path('screen-e23-seam-axis2-stationary-clearance.py')
sh=topology(F);ns=topology_over_sequence(X,F)
def trial(job):
 i,name=job
 p=audit/f'{name}-{i:02}.json'
 if p.exists():
  a=read(p);assert a['pathSha256']==proof['pathSha256'] and a['interval']==i and a['kind']==name
  return a
 x,y=X[i:i+2]
 if name=='surface':
  q=audit_cached_nonadjacent(x,y,F,ns);k=audit_from_topology(x,y,sh)
  result=dict(passed=q['allNonadjacentPairsSeparatedByScreen'] and k['allSharedPairsSeparatedBeyondSharedFeature'],nonadjacent=q,shared=k)
 else:
  b=bs[name][i];p0,p1=b['first'],b['last']
  _,signed,_,_,pin=local['with_bone'](name,p0)
  assert pin==b['atlasSha256'] and p0['rest']==p1['rest'] and b['sampleMaxMm']<=b['pointBoundMm']<=b['roundedReserveMm']
  chart=lambda z:(z+np.asarray(p0['rest'])-world)/scale
  margin=b['roundedReserveMm']+.00005
  r=screen_triangle_depth(R[F],(world+scale*x)[F],(world+scale*y)[F],p0['q'],p1['q'],p0['p'],p1['p'],scale,chart,signed,tolerance=.100-margin,max_cells=2000000,relative_bound=True)
  passed=r['allTriangleDepthIntervalsWithinGuard'];val=r['maxCertifiedUpperIncreaseMm']+margin if passed else None
  assert not passed or val<=.100 and r['violationCells']==r['unresolvedCells']==0
  result=dict(passed=passed,depthUpperMm=val,contact=r)
 a=dict(kind=name,interval=i,angles=[float(A[i]),float(A[i+1])],pathSha256=proof['pathSha256'],**result)
 tmp=p.with_suffix('.new');tmp.write_text(json.dumps(a,indent=2)+'\n');tmp.replace(p)
 print(i,name,result['passed'],result.get('depthUpperMm',''),flush=True)
 return a
if __name__=='__main__':
 tasks=[(i,k) for i in range(32) for k in ('clavicle','scapula','surface')]
 with ProcessPoolExecutor(max_workers=int(os.environ.get('AUDIT_WORKERS','4'))) as pool:
  result=list(pool.map(trial,tasks))
 groups={}
 for name in ('clavicle','scapula','surface'):
  a=[r for r in result if r['kind']==name]
  groups[name]=dict(passes=sum(r['passed'] for r in a),total=len(a),failing=[r['interval'] for r in a if not r['passed']])
  if name!='surface':groups[name]['maxCheckedDepthIncreaseMm']=max((r['depthUpperMm'] for r in a if r['passed']),default=None)
 receipt=dict(proof,geometryChecks=groups,allThreeGeometryChecksPassed=all(r['passed'] for r in result))
 (audit/'summary.json').write_text(json.dumps(receipt,indent=2)+'\n');print(json.dumps(receipt))
