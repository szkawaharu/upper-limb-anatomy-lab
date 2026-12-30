"""Transport the independently screened static 87° native geometry over
the exact archived 86–87° shoulder bone knots. Lat uses its native full
mesh field plus only free-vertex corrections. Serratus uses continuous
source geodesic weights and actual bone transform, never a blend of two
independently solved endpoint shapes. Sampled knot audit, not continuous
collision or clinical acceptance."""
from pathlib import Path
import numpy as np,json,hashlib,sys,zlib,base64,time
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
P0=Path('../../work0900/results/material-admm0900.py')
exec(P0.read_text().split('def solve_part(')[0])
OUT=Path('../../work0930/results');OLD=Path('../../work0900/results')
src=R/'20261230-0200/proof0200.json';j=json.load(open(src));v=next(x for x in j['files']if x['name']=='p85-90-native0200.json');b=zlib.decompress(base64.b64decode(v['data']));assert H(b)==v['sha'];rigs={r['elev']:r['bones']for r in json.loads(b)['rows']}
a0=rigs[87]['scapula'];T0=Rotation.from_quat(a0['q']);P0=np.array(a0['p'])/S;r0=np.array(a0['rest'])/S
# source serratus support classes and geodesic owner blend
E=np.unique(np.sort(G[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);le=N(SX[E[:,1]]-SX[E[:,0]]);a,b=E.T;graph=coo_matrix((np.r_[le,le],(np.r_[a,b],np.r_[b,a])),shape=(len(SX),len(SX))).tocsr()
d0=dijkstra(graph,indices=np.flatnonzero(C==1),directed=False,min_only=True);d1=dijkstra(graph,indices=np.flatnonzero(C==2),directed=False,min_only=True);w=np.divide(d0,d0+d1,out=np.zeros(len(SX)),where=np.isfinite(d0+d1));w[np.isinf(d0)&np.isfinite(d1)]=1;w[C==1]=0;w[C==2]=1
wg=w*w*(3-2*w)
q=np.load(OLD/'material-pixel-guard-7-4-0900.npz');guard=orig.copy();guard[q['index']]=q['position'];assert np.array_equal(guard[fix],raw[fix]);assert np.array_equal(raw[nlat:][C==1],(SX[C==1]*S).astype('<f4'))
qparts=[]
for k in np.unique(labs):
 f=Ffull[(labs[Ffull]==k).all(1)];Q,ar=basis(rest,f);ctr=rest[np.unique(f)].mean(0);rv=measures(rest,rest,f,Q,ar,ctr)[0]['volume'];qparts.append((int(k),f,Q,ar,ctr,rv))
def transport(raw87,Ln,ang,amp,w):
 # Lat independent source exact pose at each knot; additive guard delta
 # is zero on all fixed owners and shared-seam vertices.
 delta=(raw87[:nlat].astype(float)-L.astype(float))*amp
 lat=(Ln.astype(float)+delta).astype('<f4')
 assert np.array_equal(lat[fix[:nlat]],Ln[fix[:nlat]])
 r=rigs[ang]['scapula'];t=Rotation.from_quat(r['q']);p=np.array(r['p'])/S
 # Same 87 free source field gets transported by exact scapular transform
 # via source weights, with original trunk and scapula owners explicit.
 # Amplitude affects only the correction relative to independently
 # reconstructed native 87°.
 V=(B.astype(float)+(raw87[nlat:].astype(float)-B.astype(float))*amp)/S
 out=V+w[:,None]*(t.apply(T0.inv().apply(V-P0))+p-V)
 out[C==1]=SX[C==1];out[C==2]=t.apply(SX[C==2]-np.asarray(r['rest'])/S)+p
 out=(out*S).astype('<f4');assert np.array_equal(out[C==1],(SX[C==1]*S).astype('<f4'))
 exact=(t.apply(SX[C==2]-np.asarray(r['rest'])/S)+p)*S;assert np.array_equal(out[C==2],exact.astype('<f4'))
 if ang==87 and amp==1:
  # check independent transform rounding, then exact archived F32 endpoint
  assert np.max(N(out.astype(float)-raw87[nlat:].astype(float)))/S<.0001
  out=raw87[nlat:].copy()
 return np.r_[lat,out]
manifest=json.load(open('../results/lat-lower-native0630.json'));rows=[];baseBad=None;previous={}
for ang in [86+i/32 for i in range(33)]:
 rr=next(r for r in manifest['rows']if r['angle']==ang);buf=(Path('/tmp/native-lat-lower0630')/rr['file']).read_bytes();assert H(buf)==rr['sha'];Ln=np.frombuffer(buf,'<f4').reshape(-1,3)
 for mode in ['constant','ramp']:
  amp=1. if mode=='constant' else (ang-86)**2*(3-2*(ang-86))
  a=transport(raw,Ln,ang,amp,wg);b=transport(guard,Ln,ang,amp,wg)
  if ang==87:assert np.array_equal(a,raw)and np.array_equal(b,guard)
  aa=a.astype(float)/S;bb=b.astype(float)/S;partrows=[]
  for k,f,Q,ar,ctr,rv in qparts:
   q0,s0=measures(rest,aa,f,Q,ar,ctr);q1,s1=measures(rest,bb,f,Q,ar,ctr);old=(s0[:,0]>2)|(s0[:,1]<.5);new=(s1[:,0]>2)|(s1[:,1]<.5)
   partrows.append({'part':k,'baseDirection':int(old.sum()),'candidateDirection':int(new.sum()),'addedDirection':int((new&~old).sum()),'removedDirection':int((old&~new).sum()),'baseEdge':q0['edgeBad'],'candidateEdge':q1['edgeBad'],'baseArea':q0['areaBad'],'candidateArea':q1['areaBad'],'baseVolumeRatio':q0['volume']/rv if abs(rv)>1e-9 else None,'candidateVolumeRatio':q1['volume']/rv if abs(rv)>1e-9 else None})
  row={'angle':ang,'mode':mode,'amp':amp,'sourceLatSHA':rr['sha'],'baseSHA':H(a.tobytes()),'candidateSHA':H(b.tobytes()),'parts':partrows,'totals':{k:sum(x[k]for x in partrows)for k in ['baseDirection','candidateDirection','addedDirection','removedDirection','baseEdge','candidateEdge','baseArea','candidateArea']},'fixedExact':True}
  if mode in previous:row['candidateMaxKnotMoveMm']=float(N(bb-previous[mode]).max())
  previous[mode]=bb
  rows.append(row)
  print(ang,mode,row['totals'],flush=True)
  if ang in [86,86.5,87] and mode=='constant':
   idx=np.flatnonzero(np.any(b!=np.r_[Ln,B],1));np.savez_compressed(OUT/f'guard-path-{ang:g}0930.npz',lat=b[:nlat],serr=b[nlat:],baseLat=a[:nlat],baseSerr=a[nlat:],angle=ang)
(OUT/'guard-transport0930.json').write_text(json.dumps({'scope':'33 exact bone/native lat knots at 86–87°, serratus owner transport using source geodesic weights; two static correction schedules, no continuous contact proof.', 'rows':rows,'releaseReady':False},indent=2))
