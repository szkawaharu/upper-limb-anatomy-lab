"""Independent full native shape audit of polynomial temporal correction.
All native mesh source identities and supports verified; 33 exact archived
bone/lat poses; no inter-knot or contact acceptance inferred."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time
P0=Path('../../work0930/results/guard-transport0930.py')
exec(P0.read_text().split('manifest=json.load')[0])
manifest=json.load(open('../results/lat-lower-native0630.json'))
q=np.load(OUT/'guard-temporal-area-coeff0930.npz');ids=q['index'];coeff=q['coeff'];assert not fix[ids].any()
F=Ffull;Q,ar=basis(rest,F);fpart=labs[F[:,0]];assert np.all(labs[F]==fpart[:,None]);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);le=N(rest[E[:,1]]-rest[E[:,0]]);rows=[];path=OUT/'temporal-area-knots';path.mkdir(exist_ok=True);bad=lambda v:(v<.5)|(v>2);badD=lambda v:(v[:,0]>2)|(v[:,1]<.5)
for ang in [86+i/32 for i in range(33)]:
 rr=next(r for r in manifest['rows']if r['angle']==ang);buf=(Path('/tmp/native-lat-lower0630')/rr['file']).read_bytes();assert H(buf)==rr['sha'];Ln=np.frombuffer(buf,'<f4').reshape(-1,3)
 A=transport(raw,Ln,ang,1.,wg);B0=transport(guard,Ln,ang,1.,wg);v=B0.astype(float)/S;d=87-ang;v[ids]+=d*coeff[0]+d*d*coeff[1];B1=(v*S).astype('<f4');assert np.array_equal(B1[fix],B0[fix])
 if ang==87:assert np.array_equal(B1,guard)
 a=A.astype(float)/S;b=B1.astype(float)/S;s0=np.linalg.svd(jgrad(a,F,Q),compute_uv=False);s1=np.linalg.svd(jgrad(b,F,Q),compute_uv=False);e0=N(a[E[:,1]]-a[E[:,0]])/le;e1=N(b[E[:,1]]-b[E[:,0]])/le;a0=s0[:,0]*s0[:,1];a1=s1[:,0]*s1[:,1];old=badD(s0);new=badD(s1);vol=[]
 for k,ff,_,_,ctr,rv in qparts:
  def vv(v):
   t=v[ff]-ctr;return float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6)
  vol.append({'part':k,'base':vv(a)/rv if abs(rv)>1e-9 else None,'candidate':vv(b)/rv if abs(rv)>1e-9 else None})
 row={'angle':ang,'sourceLatSHA':rr['sha'],'baseSHA':H(A.tobytes()),'candidateSHA':H(B1.tobytes()),'baseDirection':int(old.sum()),'candidateDirection':int(new.sum()),'addedDirection':int((new&~old).sum()),'removedDirection':int((old&~new).sum()),'baseEdge':int(bad(e0).sum()),'candidateEdge':int(bad(e1).sum()),'addedEdge':int((bad(e1)&~bad(e0)).sum()),'baseArea':int(bad(a0).sum()),'candidateArea':int(bad(a1).sum()),'addedArea':int((bad(a1)&~bad(a0)).sum()),'maxTemporalRepairMm':float(N(b-B0.astype(float)/S).max()),'volume':vol,'fixedExact':True}
 rows.append(row);print({k:v for k,v in row.items()if k not in ('volume','baseSHA','candidateSHA','sourceLatSHA')},flush=True)
 (path/f'base-{ang:g}.f32').write_bytes(A.tobytes());(path/f'candidate-{ang:g}.f32').write_bytes(B1.tobytes())
(OUT/'guard-temporal-area-full0930.json').write_text(json.dumps({'scope':__doc__,'coeffSHA':H((OUT/'guard-temporal-area-coeff0930.npz').read_bytes()),'rows':rows,'releaseReady':False},indent=2))
