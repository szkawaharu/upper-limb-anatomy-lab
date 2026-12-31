"""Grid-independent necessary SAME-source stock target bound. A path from
native source point along its original triangle and source mesh edges to
an existing static proxy point has known geometric length. A deformation
with unchanged full-material max local singular value 2 bounds the
mapped path length by 2x. Therefore the target projected distance
from that static point must not exceed 2x source path length.
A witness rules out that particular target, not other coverage, not
anatomical feasibility or permission to change an attachment."""
from pathlib import Path
import numpy as np,json,hashlib
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
O=Path('../grid1300');P=O/'serratus';D=Path('../grid1330');H=lambda b:hashlib.sha256(b).hexdigest();X=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3);F=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);s=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);q=json.load(open(P/'canonical-source-receipt.json'));assert H(X.tobytes())==q['canonicalSourceMmSHA']
# de-duplicate zero-length and repeated source edges; input topology is
# original raw closed material faces, not posed/stock coarse triangles.
edge=np.unique(np.sort(np.concatenate([F[:,[0,1]],F[:,[1,2]],F[:,[2,0]]]),axis=1),axis=0);l=np.linalg.norm(X[edge[:,0]]-X[edge[:,1]],axis=1);assert l.min()>0
A=coo_matrix((np.r_[l,l],(np.r_[edge[:,0],edge[:,1]],np.r_[edge[:,1],edge[:,0]])),shape=(len(X),len(X))).tocsr()
ds,pred,source=dijkstra(A,directed=False,indices=np.flatnonzero(s),min_only=True,return_predecessors=True);assert np.all(ds[s]==0)
q=json.load(open(D/'serratus-visible-source1330.json'));rows=[];witness=[]
for mode in ['fixed','slide']:
 rc=json.load(open(O/'ci-samebody'/mode/'receipt.json'))
 for view in ['lateral','oblique']:
  cam=next(e['r']['camera']for e in rc['frames']if e['view']==view and not e['both']);axis=np.array([np.sin(cam['yaw'])*np.cos(cam['pitch']),np.sin(cam['pitch']),np.cos(cam['yaw'])*np.cos(cam['pitch'])]);proj=np.eye(3)-np.outer(axis,axis);a=[x for x in q['samples']if x['mode']==mode and x['view']==view and x['sourceDistanceMm']<=.5]
  out=[];bad=0
  for v in a:
   x=np.array(v['nativePointMm']);y=np.array(v['stockPosePointMm']);f=F[v['nativeTriangle']];l0=np.linalg.norm(X[f]-x,axis=1);dist=l0+ds[f];good=np.isfinite(dist);score=np.full(3,-np.inf);target=np.zeros(3);anchors=source[f[good]];target[good]=np.linalg.norm((y-X[anchors])@proj,axis=1);score[good]=target[good]-2*dist[good];k=int(np.argmax(score))
   if not np.any(good):continue
   corner=int(f[k]);anchor=int(source[corner]);assert s[anchor];out.append((float(dist[k]),float(score[k])));bad+=score[k]>1
   if score[k]<=1:continue
   # Verify all path edges and reconstruct distance independent of Dijkstra.
   path=[corner];cur=corner
   while cur!=anchor:
    cur=int(pred[cur]);assert cur>=0 and len(path)<len(X);path.append(cur)
   path=np.array(path,int);ed=np.linalg.norm(X[path[1:]]-X[path[:-1]],axis=1).sum();assert abs((ed+l0[k])-dist[k])<1e-8 and np.all(A[path[:-1],path[1:]].A1>0)
   witness.append({'mode':mode,'view':view,'xy':v['xy'],'originalSourceTriangle':v['nativeTriangle'],'nativeSourceMm':x.tolist(),'staticRawIndex':anchor,'pathRawIndices':path.tolist(),'materialPathLengthMm':float(dist[k]),'desiredProjectedDistanceFromStaticPointMm':float(target[k]),'maxProjectedDistanceMm':float(2*dist[k]),'strictMarginMm':float(score[k])})
  r={'mode':mode,'view':view,'sourceMatches':len(a),'staticMaterialPathExists':len(out),'necessaryFailureWith1MmMargin':int(bad),'medianShortestWitnessPathMm':float(np.median([v[0]for v in out])),'largestStrictMarginMm':max(v[1]for v in out)};rows.append(r);print(r,flush=True)
(D/'material-path-bound1330.json').write_text(json.dumps({'scope':__doc__,'sourceVertices':len(X),'sourceFaces':len(F),'staticSourceRaw':int(s.sum()),'sourceEdges':len(edge),'rows':rows,'witnesses':witness,'releaseReady':False},indent=2))
