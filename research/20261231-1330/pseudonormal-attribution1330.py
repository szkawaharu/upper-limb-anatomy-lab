"""Attribute reverse signed-distance disagreement to exact original LAT
source components and nearest face interior/edge/vertex. Not a new
attachment or anatomical claim. For each mismatch, independent ray
and VTK enclosed check are required before interpretation."""
from pathlib import Path
import numpy as np,json,sys,importlib.util
def load(n,f):
 s=importlib.util.spec_from_file_location(n,f);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
wd=load('wd','research/20261231-1330/whole-depth1330.py');nd=load('nd','research/20261231-1330/native-depth1330.py');L=Path('../grid1200');O=Path('../grid1300');N=len(np.fromfile(O/'serratus/canonicalSourceMm.bin','<f8'))//3
l=np.load('research/20261229-2330/native-lat-source2330.npz');F0=l['F'];labels=l['labels'];src=np.fromfile('/tmp/native-lat-field0200/sourceFloat32.bin','<f4').reshape(-1,3).astype(float)/.00555;components={}
for c in np.unique(labels):
 fs=F0[labels[F0[:,0]]==c];A=src[fs];center=A.reshape(-1,3).mean(0);A=A-center;v=np.einsum('ij,ij->i',A[:,0],np.cross(A[:,1],A[:,2])).sum()/6;components[int(c)]={'rawFaces':len(fs),'signedVolumeMm3':float(v)}
rows=[]
for mode in ['fixed','slide']:
 for stage,k,j in [('initial',f'commoncoarsecover-{mode}-h12-p000-w5','serratus-canonical-chart-h12'),('joint',f'joint-native-serratus-{mode}-h12-lat',f'joint-native-serratus-{mode}-h12-serratus')]:
  P=L/(k+'-part');Q=O/(j+'-part');X=np.fromfile(P/f'{mode}-decoded.bin','<f8').reshape(-1,3)/.00555;F=np.fromfile(P/f'{mode}-faces.bin','<u4').reshape(-1,3);parents=np.fromfile(P/f'{mode}-parents.bin','<u4');V=np.fromfile(Q/'serratus-decoded.bin','<f8').reshape(-1,3)[:N]/.00555
  with nd.Mesh(X,F)as m:d,face,b,flag,w=m.query(V)
  # Only native inside candidates > .1mm, plus a deterministic outside
  # subset for cross-check. Already audited all full signs in native-depth.
  ids=np.flatnonzero((d<-.1)&(flag==0));S=wd.surf(X,F);dn,sel=wd.signed(S,V[ids]);assert len(sel)==len(ids)
  mis=ids[dn>.0];comp=labels[F0[parents[face[mis]],0]];z=(b[mis]<1e-7).sum(1);ranges=[]
  for c in np.unique(comp):
   use=comp==c;k0=mis[use];ranges.append({'sourceComponent':int(c),'mismatchPoints':len(k0),'rawComponent':components[int(c)],'nearestVertex':int((z[use]>=2).sum()),'nearestEdge':int((z[use]==1).sum()),'nearestFaceInterior':int((z[use]==0).sum()),'depthQuantilesMm':np.quantile(-d[k0],[0,.5,.95,1]).tolist()})
  w2=np.flatnonzero(w>1);q={'mode':mode,'stage':stage,'mismatchCount':len(mis),'sourceComponents':ranges,'winding2Witnesses':[{'rawSerratusIndex':int(i),'depthMm':float(-d[i]),'nearestLATParent':int(parents[face[i]]),'nearestSourceComponent':int(labels[F0[parents[face[i]],0]])}for i in w2]};rows.append(q);print(q,flush=True)
Path('../grid1330/pseudonormal-attribution1330.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
