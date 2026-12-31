"""Diagnostic SAT overlap proxy for exact inherited posterior/LAT
source-separated contact parents at the checked attenuation endpoint.
This is not a penetration distance certificate or clinical measurement."""
import numpy as np,json,gzip,hashlib
from pathlib import Path
import sys
D=Path('../grid1400');R=Path('/tmp/stock-component1000');P=Path('../grid1500/deltoid-raw');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];Q=D/(tag+'-part');O=D/(tag+'-parts');r=json.load(gzip.open(O/'v60DeltPost--v59Lat-ledger.json.gz'));A=np.fromfile(Q/'deltpost-decoded.bin','<f8').reshape(-1,3)/S;F=np.fromfile(Q/'deltpost-faces.bin','<u4').reshape(-1,3);X=np.fromfile(Q/'deltpost-source-mm.bin','<f8').reshape(-1,3);p0=np.fromfile(Q/'deltpost-parents.bin','<u4')
sr=json.load(open(R/'receipt.json'));rec=next(x for x in sr['source']if x['id']=='v59Lat');pose=next(x for x in sr['poses']if x['angle']==135);B=np.fromfile(R/pose['files']['v59Lat']['name'],'<f4').reshape(-1,3).astype(float)/S;FB=np.fromfile(R/'reference'/rec['files']['faces']['name'],'<u4').reshape(-1,3);pairs=np.fromfile(O/'v60DeltPost--v59Lat-pairs.u32','<u4').reshape(-1,2);K=np.array([(w['parentA']<<32)|w['parentB']for w in r['witnesses']],np.uint64);key=(p0[pairs[:,0]].astype(np.uint64)<<np.uint64(32))|pairs[:,1].astype(np.uint64);pairs=pairs[np.isin(key,K)]
a=A[F[pairs[:,0]]];b=B[FB[pairs[:,1]]];ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);axes=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);norm=np.linalg.norm(axes,axis=2);valid=norm>1e-13;axes/=np.maximum(norm[:,:,None],1e-13);ap=np.einsum('nvc,nkc->nvk',a,axes);bp=np.einsum('nvc,nkc->nvk',b,axes);g=np.where(np.c_[valid,valid],np.c_[ap.max(1)-bp.min(1),bp.max(1)-ap.min(1)],np.inf);dep=g.min(1);cent=X[F[pairs[:,0]]].mean(1)
# For each original posterior parent use exact original source vertices
# and the original coarse guide skin weights, not an attachment claim.
raw=next(x for x in sr['source']if x['id']=='v60DeltPost');w=np.fromfile(R/'reference'/raw['files']['weights']['name'],'<f4');par=np.fromfile(P/'v60DeltPost-parent.bin','<u4');fr=np.fromfile(P/'v60DeltPost-faces.bin','<u4').reshape(-1,3);xr=np.fromfile(P/'v60DeltPost-rest64.bin','<f8').reshape(-1,3)/S
tri=xr[fr[p0[pairs[:,0]]]];u=tri[:,1]-tri[:,0];v=tri[:,2]-tri[:,0];q=cent-tri[:,0];uu=np.sum(u*u,1);uv=np.sum(u*v,1);vv=np.sum(v*v,1);uq=np.sum(u*q,1);vq=np.sum(v*q,1);den=uu*vv-uv*uv;s=(uq*vv-vq*uv)/den;t=(vq*uu-uq*uv)/den;ww=np.c_[1-s-t,s,t];weights=np.sum(ww*w[par[fr[p0[pairs[:,0]]]]],1)
rows=[]
for lo,hi in [(0,.15),(.15,.4),(.4,.85),(.85,1.01)]:
 sel=(weights>=lo)&(weights<hi)
 if sel.any():rows.append(dict(guideRange=[lo,hi],childPairs=int(sel.sum()),parentPairs=len(set((int(p0[i]),int(j))for i,j in pairs[sel])),overlapQuantileMm=np.quantile(dep[sel],[0,.1,.5,.9,1]).tolist(),boundsMm=[cent[sel].min(0).tolist(),cent[sel].max(0).tolist()]))
meta=dict(scope=__doc__,tag=tag,exactParentPairs=r['newSourceSeparatedParentPairs'],childPairs=len(pairs),overlapQuantileMm=np.quantile(dep,[0,.1,.5,.9,1]).tolist(),rows=rows,releaseReady=False);print(meta);Path('research/20261231-2000/lat-contact-diagnosis2000.json').write_text(json.dumps(meta,indent=2))
