"""Source-conditioned exploration: for exact trunk-owned trapezius triangles
the original separated rhomboid source is an explicit feasible reference
before fixed-boundary constraints. Draw toward that reference only on
estimated free rhomboid support; independently screen shape and all contacts.
Not a changed attachment model and not accepted without checks."""
import numpy as np,json,hashlib,sys
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
from pathlib import Path
D=Path('work0300');R=Path('/tmp/stock-trap0300');A=D/'payload';K='v58RhomboidMinor';S=.00555;a=float(sys.argv[1]);F=np.fromfile(R/'reference'/f'{K}-faces.bin','<u4').reshape(-1,3);X=np.fromfile(R/'reference'/f'{K}-rest.bin','<f4').reshape(-1,3).astype(float)/S;V=np.fromfile(R/f'{K}-{a:g}.f32','<f4').reshape(-1,3).astype(float)/S;pin=np.fromfile(D/'results/rhomboid-protected.u8','u1').astype(bool);F0=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');T0=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);T=np.fromfile(A/f'trap-{a:g}.f32','<f4').reshape(-1,3).astype(float)/S
q=json.load(open(D/f'rhomb-audit-base-{a:g}/receipt.json'))['rows']['v59TrapUpper'];p=np.array([[i,j]for i,j,*_ in q['newSourceSeparated']],int);sel=(C[F0[p[:,1]]]==1).all(1);seed=np.unique(F[p[sel,0]]);print('seed',a,len(seed),'rest displacement mm',np.quantile(np.linalg.norm(V[seed]-X[seed],axis=1),[0,.1,.5,.9,1]),'trunk identity error',np.max(np.abs(T[np.unique(F0[p[sel,1]])]-T0[np.unique(F0[p[sel,1]])])))
E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);norm=lambda v:np.linalg.norm(v,axis=-1);l=norm(X[E[:,1]]-X[E[:,0]]);G=csr_matrix((np.r_[l,l],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X)));d=dijkstra(G,indices=seed,min_only=True);dp=dijkstra(G,indices=np.flatnonzero(pin),min_only=True);smooth=lambda z:np.clip(z,0,1)**2*(3-2*np.clip(z,0,1));ar=lambda x:norm(np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]]));ar0=ar(X);ev=norm(V[E[:,1]]-V[E[:,0]])/l;av=ar(V)/ar0
rows=[]
for rad in (4,8,12):
 for strength in (.125,.25,.5,1):
  mask=(1-smooth(d/rad))*smooth(dp/3)*strength;mask[pin]=0
  P=(V+(X-V)*mask[:,None]);P=(P*S).astype('<f4');assert np.array_equal(P[pin],(V[pin]*S).astype('<f4'));Y=P.astype(float)/S;e=norm(Y[E[:,1]]-Y[E[:,0]])/l;b=ar(Y)/ar0
  newE=((ev>=.5)&(e<.5))|((ev<=2)&(e>2));newA=((av>=.5)&(b<.5))|((av<=2)&(b>2));worseE=((ev<.5)&(e<ev-1e-7))|((ev>2)&(e>ev+1e-7));worseA=((av<.5)&(b<av-1e-7))|((av>2)&(b>av+1e-7))
  tag=f'sourceramp-{rad}-{int(strength*1000)}';row=dict(tag=tag,angle=a,radiusMm=rad,strength=strength,changed=int(np.any(Y!=V,1).sum()),maxMoveMm=float(norm(Y-V).max()),newEdges=int(newE.sum()),newAreas=int(newA.sum()),worseEdges=int(worseE.sum()),worseAreas=int(worseA.sum()),sha=hashlib.sha256(P.tobytes()).hexdigest());rows.append(row)
  if not any(row[k]for k in ('newEdges','newAreas','worseEdges','worseAreas')):P.tofile(D/'results'/f'{tag}-{a:g}.f32')
  print(tag,row['changed'],row['maxMoveMm'],row['newEdges'],row['newAreas'],row['worseAreas'])
(D/'results'/f'source-anchor-ramp-{a:g}.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
