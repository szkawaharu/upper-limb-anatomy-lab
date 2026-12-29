"""Test temporally tapered exact strong static correction on original native
p90 chart. This is only shape/volume sampled screening; no contact/release pass."""
import numpy as np,json,hashlib
from pathlib import Path as P
S=.00555
H=lambda b:hashlib.sha256(b).hexdigest()
D=P('recovery1226-1830/work/next90/1830-p90-trap-80-90-smallface.npz')
assert hashlib.file_digest(open(D,'rb'),'sha256').hexdigest()=='5b598ebba68affab46d97c9d1a20c18c8700a26d4179715024155a1d22cee8d0'
z=np.load(D);A=z['anglesDeg'];X=z['rest'];F=z['sourceFaces'];C=z['classes'];Q=z['nodesWorldFloat32']
N=lambda x:np.linalg.norm(x,axis=-1)
p=P('../repo/research/20261230-0400/divfree100-cumulative-0.35-0400.npz');assert H(p.read_bytes())=='de893ac4f877919bd2fe54bf514328cde12961c3ec6a8662d34d65ddad22ee59';d=np.load(p);idx=d['index'];target=d['position'];assert not C[idx].any();assert H(Q[-1].tobytes())=='5ec0c89977e7cf03b9dfa73fcd560cfecd188e23bdc8114d6212540a0a5211ba'
diff=target.astype(float)-Q[-1,idx].astype(float)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));assert L.min()>0 and A0.min()>0
ctr=X.mean(0);x=X[F]-ctr;V0=np.einsum('ij,ij->i',x[:,0],np.cross(x[:,1],x[:,2])).sum()/6
def metric(q):
 v=q.astype(float)/S;e=N(v[E[:,1]]-v[E[:,0]])/L;a=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A0;vv=v[F]-ctr;vol=float(np.einsum('ij,ij->i',vv[:,0],np.cross(vv[:,1],vv[:,2])).sum()/(6*V0));return e,a,vol
bad=lambda x:(x<.5)|(x>2)
severity=lambda x:np.maximum(.5-x,0)+np.maximum(x-2,0)
report={'scope':__doc__,'targetSHA':H(p.read_bytes()),'sourceSHA':hashlib.file_digest(open(D,'rb'),'sha256').hexdigest(),'trials':[],'releaseReady':False}
O=P('../checkpoint0500');O.mkdir(exist_ok=True)
for lo in [87.,88.,89.,89.5]:
 rows=[];track=[];prev=None;prevAngle=None
 for i in np.flatnonzero(A>=lo):
  e=A[i];t=(e-lo)/(90-lo);weight=t*t*(3-2*t);q=Q[i].copy();q[idx]=(q[idx].astype(float)+weight*diff).astype('<f4');assert np.array_equal(q[C!=0],Q[i,C!=0])
  if e==90:assert np.array_equal(q[idx],target)
  be,ba,bv=metric(Q[i]);ce,ca,cv=metric(q);ne=np.flatnonzero(bad(ce)&~bad(be));na=np.flatnonzero(bad(ca)&~bad(ba));we=np.flatnonzero(severity(ce)>severity(be)+1e-9);wa=np.flatnonzero(severity(ca)>severity(ba)+1e-9)
  change=(q[idx].astype(float)-Q[i,idx].astype(float))/S;rate=0 if prev is None else float(N(change-prev).max()/(e-prevAngle));prev=change;prevAngle=e
  rows.append({'angle':float(e),'weight':float(weight),'baseBadEdge':int(bad(be).sum()),'baseBadFace':int(bad(ba).sum()),'candidateBadEdge':int(bad(ce).sum()),'candidateBadFace':int(bad(ca).sum()),'newEdges':ne.tolist(),'newFaces':na.tolist(),'worseEdges':len(we),'worseFaces':len(wa),'baseVolume':bv,'volume':cv,'maxMoveMm':float(N(change).max()),'maxExtraMotionMmPerDeg':rate});track.append(q[idx].copy())
 out={'lo':lo,'frames':len(rows),'newEdgeMax':max(len(r['newEdges']) for r in rows),'newFaceMax':max(len(r['newFaces']) for r in rows),'candidateEdgeMax':max(r['candidateBadEdge']for r in rows),'candidateFaceMax':max(r['candidateBadFace']for r in rows),'worseEdgeMax':max(r['worseEdges']for r in rows),'worseFaceMax':max(r['worseFaces']for r in rows),'maxExtraMotionMmPerDeg':max(r['maxExtraMotionMmPerDeg']for r in rows),'end':rows[-1],'rows':rows};report['trials'].append(out); print({k:v for k,v in out.items()if k not in ['rows','end']},flush=True);(O/'ramp-shape0500.json').write_text(json.dumps(report,indent=2))
 if not out['newEdgeMax'] and not out['newFaceMax'] and not out['worseEdgeMax'] and not out['worseFaceMax'] and all(.95<=r['volume']<=1.05 for r in rows):
  # Compact candidate, not publication. Exact per-knot values for further contact tests.
  np.savez_compressed(O/f'ramp-{lo:g}-shape-only0500.npz',index=idx,angles=A[A>=lo],position=np.stack(track),sourceSHA=report['sourceSHA'])
