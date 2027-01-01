"""Resolution screen for true-owner-conforming free deformation near rigid
clavicle rim. Compare source patch H6/H3/H2 grid support locks, not
change any owner or source coordinate. Exact owner supports conservative."""
import numpy as np,json
from pathlib import Path
P=Path('../grid1400/upper-contact-h3-bidirectional-b0130-part');D=Path('research/20270101-0930');G=Path('../grid0930');X=np.fromfile(P/'trap-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(P/'trap-faces.bin','<u4').reshape(-1,3);X0=np.fromfile(P/'trap-source-original.bin','<f8').reshape(-1,3);F0=np.fromfile(P/'trap-source-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(P/'trap-parents.bin','<u4');owner=np.fromfile('../grid1400/trap/trap-owner.u8','u1')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
lo=np.array([72.,312.,12.]);hi=np.array([120.,336.,60.]);ids=np.flatnonzero(((X0>=lo)&(X0<=hi)).all(1)&(owner!=0));Z=np.load(G/'upper-new-visible0930.npz');rows=[]
for h in [6.,3.,2.]:
 n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;pj,pw=weights(X0[ids],lo,n,h);pins=np.unique(pj[pw>0]);bd=np.flatnonzero(((node==lo)|(node==hi)).any(1));fixed=np.union1d(pins,bd);free=np.setdiff1d(np.arange(len(node)),fixed);views=[]
 for kind in Z.files:
  a=Z[kind]
  for yaw in np.unique(a[:,0]):
   x=a[a[:,0]==yaw];child=x[:,4].astype(int);pos=np.einsum('ij,ijk->ik',x[:,5:8],X[F[child]]);inside=((pos>=lo)&(pos<=hi)).all(1);border=x[:,8]>0;own=owner[F0[pa[child]]];allOwner=(own==2).all(1);j,w=weights(np.clip(pos,lo,hi),lo,n,h);fraction=np.sum(w*np.isin(j,free),axis=1);live=inside&(fraction>1e-12)
   views.append(dict(kind=kind,yaw=int(yaw),insideBoundary=int((inside&border).sum()),freeBoundary=int((live&border).sum()),freeBoundaryWeightGT25=int((live&border&(fraction>.25)).sum()),allOwnerBoundary=int((inside&allOwner&border).sum()),nonOwnerBoundaryFree=int((live&border&~allOwner).sum())))
 rows.append(dict(stepMm=h,dims=n.tolist(),ownerPoints=len(ids),ownerSupportNodes=len(pins),boundaryNodes=len(bd),fixedNodes=len(fixed),freeNodes=len(free),views=views))
 print(h,len(free),[(r['kind'],r['yaw'],r['freeBoundary'],r['freeBoundaryWeightGT25'])for r in views if r['yaw'] in [0,315]])
(D/'upper-lip-support-resolution0930.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
