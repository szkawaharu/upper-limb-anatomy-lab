"""Feasibility of a joint ambient material mesh for three pectoralis surfaces.
One common tetrahedral space (not three overlapping independent tessellations)
would allow a shared piecewise affine map and later conforming face splitting.
Test exact source vertices with no near-point merge, and do not replace hard
pins or claim that a positive ambient element alone certifies surface contact.
"""
from pathlib import Path as P
import numpy as np,json,time
from scipy.spatial import Delaunay,QhullError
R=P('research')
src=(R/'pec_three_early_contact2_1200.py').read_text()
exec(compile(src[:src.index("src=(R/")],'exact material inputs','exec'))
O=P('test-results/v077-pec-ambient1330');O.mkdir(parents=True,exist_ok=True)
V=np.concatenate([raw[k]['V']for k in names]+[mats[k]['W']for k in names]);assert len(V)==off[-1]
# No near merge or coordinate change. Exact duplicate points are one ambient position.
U,first,ui,counts=np.unique(V,axis=0,return_index=True,return_inverse=True,return_counts=True)
pinRaw=np.concatenate([raw[k]['pin']for k in names]);pinM=[]
for k in names:
 m=mats[k];p=np.zeros(len(m['W']),bool);p[m['I']]=raw[k]['pin'][m['major']];pinM.append(p)
pin=np.r_[pinRaw,*pinM];rep=first.copy()
for i in np.flatnonzero(pin):rep[ui[i]]=i
assert np.array_equal(V[rep],U)
print('AMBIENT_INPUT',json.dumps({'total':len(V),'unique':len(U),'exactDuplicateGroups':int((counts>1).sum()),'fixedCopies':int(pin.sum())}),flush=True)
out=[]
for label,points,mapPts in [('surfaceAndMaterial',U,np.arange(len(U))),('surfaceOnly',U[np.unique(ui[:off[3]])],np.unique(ui[:off[3]]))]:
 try:
  t=time.monotonic();tri=Delaunay(points,qhull_options='Qbb Qc Qz Q12');E=tri.simplices;assert E.min()>=0 and E.max()<len(points)
 except QhullError as e:
  out.append({'label':label,'error':str(e)[:1000]});continue
 used=np.unique(E);R0=np.stack([points[E[:,j]]-points[E[:,0]]for j in (1,2,3)],axis=2);det=np.linalg.det(R0);deg=det==0;vol=np.abs(det)/6
 rec={'label':label,'points':len(points),'elements':len(E),'sourceMissingVertices':len(points)-len(used),'sourceCoplanarOmitted':len(tri.coplanar),'sourceExactZeroDet':int(deg.sum()),'sourceSmallVolumeBelow1e-12':int((vol<1e-12).sum()),'minSourceVolume':float(vol.min()),'medianSourceVolume':float(np.median(vol)),'seconds':time.monotonic()-t,'poses':[]}
 print('AMBIENT_MESH',json.dumps(rec),flush=True)
 # Do not silently remove zero source volume elements; report all separately.
 for a in [.000625,.0025,.02,.12]:
  q=np.load(EARLY_DIR/f'diagnostic-a{a:g}.npz');assert np.array_equal(q['offset'],off);Y=q['coordinatesMm'];Z=Y[rep];delta=np.linalg.norm(Y-Z[ui],axis=1);conflict=delta[pin].max()
  # Exact raw pins are never changed: if duplicate fixed values are incompatible,
  # do not treat the representative map as even a valid proposal.
  X=Z[mapPts];R1=np.stack([X[E[:,j]]-X[E[:,0]]for j in (1,2,3)],axis=2);d=np.linalg.det(R1);J=d[~deg]/det[~deg];bad=J<=0
  row={'a':a,'duplicateMaxMm':float(delta.max()),'fixedDuplicateConflictMm':float(conflict),'rawSourceZeroTetCount':int(deg.sum()),'nonpositive':int(bad.sum()),'bandOut':int(((J<.5)|(J>2)).sum()),'negativeRestVolumeMm3':float(vol[~deg][bad].sum()),'minJ':float(J.min()),'maxJ':float(J.max()),'missingRetained':len(points)-len(used),'strictAmbientCandidate':bool(not deg.any()and len(used)==len(points)and conflict==0 and not bad.any())}
  rec['poses'].append(row);print('AMBIENT_POSE',json.dumps({'label':label,**row}),flush=True)
 out.append(rec);(O/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':out,'releaseReady':False},indent=2))
