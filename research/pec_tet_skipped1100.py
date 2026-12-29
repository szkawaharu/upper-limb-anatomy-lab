import numpy as np,json,hashlib
from pathlib import Path
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree
import vtk
R=Path('/tmp/v077-1100/modules');src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
D=Path('/tmp/v077-1030/pec');O=Path('/tmp/v077-1100/tet-skipped');O.mkdir(exist_ok=True)
def read(path,cols):
 rows=[l.split('#')[0].split()for l in path.read_text().splitlines() if l.split('#')[0].split()];return np.array([[float(x)for x in a[:cols]]for a in rows[1:]])
def vstats(V,F):
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);_,c=np.unique(E,axis=0,return_counts=True);return {'boundaryEdges':int((c==1).sum()),'nonmanifoldEdges':int((c>2).sum())}
rows=[]
for id in ['v60PecStern','v60PecClav']:
 d=D/id;q=np.load(d/'source-raw-and-lift.npz');X=q['positionsMm'];F=q['faces'];pin=q['rawFixed0']|q['rawFixed1']
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);S=coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(len(X),len(X))).tocsr();n,L=connected_components(S,directed=False);ix=np.flatnonzero(L==0);m=np.full(len(X),-1,int);m[ix]=np.arange(len(ix));V=X[ix];G=m[F[L[F[:,0]]==0]];P0=pin[ix]
 nd=read(d/'component0.1.node',4);el=read(d/'component0.1.ele',5);W=nd[:,1:];idx={int(a):i for i,a in enumerate(nd[:,0])};T=np.array([[idx[int(v)]for v in x[1:]] for x in el],int)
 dist,I=cKDTree(W).query(V);bound=np.sort(T[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3),axis=1);u,c=np.unique(bound,axis=0,return_counts=True);boundary=set(map(tuple,u[c==1]));expected=set(map(tuple,np.sort(I[G],axis=1)));missing=expected-boundary;new=boundary-expected
 skip=read(d/'component0_skipped.face',4)[:,1:].astype(int);Sskip={tuple(sorted(idx[int(i)]for i in z))for z in skip};dF={tuple(sorted(I[f])):i for i,f in enumerate(G)}
 skipped=[dF.get(x)for x in Sskip]
 de=np.linalg.det(np.stack([W[T[:,j]]-W[T[:,0]]for j in [1,2,3]],axis=2));vol0=float(np.einsum('ij,ij->i',(V-V.mean(0))[G[:,0]],np.cross((V-V.mean(0))[G[:,1]],(V-V.mean(0))[G[:,2]])).sum()/6)
 hits,unk,aa=enumerate_pairs(V[G],V[G],G,G,True)
 s=[]
 for j in skipped:
  if j is None:continue
  v=V[G[j]];e=np.linalg.norm(v[[0,1,2]]-v[[1,2,0]],axis=1)
  s.append({'face':int(j),'vertex':G[j].tolist(),'globalRawVertex':ix[G[j]].tolist(),'fixed':P0[G[j]].tolist(),'areaMm2':float(np.linalg.norm(np.cross(v[1]-v[0],v[2]-v[0]))/2),'edgeMm':e.tolist(),'coords':v.tolist(),'intersects':[list(x)for x in hits if j in x],'unresolved':[list(x)for x in unk if j in x]})
 rec={'id':id,'sourceV':len(V),'sourceF':len(G),'tetV':len(W),'tetCount':len(T),'sourceBoundaryMissing':len(missing),'candidateBoundaryNew':len(new),'sourceSkipped':len(Sskip),'skippedMatchMissing':len(Sskip&missing),'minTetVol':float(abs(de).min()/6),'volumeRatio':float(abs(de).sum()/6/abs(vol0)),'sourceBijection':len(np.unique(I))==len(V),'sourceMaxError':float(dist.max()),'nonmanifoldTetFace':int((c>2).sum()),'sourceSelfIntersections':len(hits),'sourceSelfUnresolved':len(unk),'sourceSelfPairs':sorted(hits),'sourceSelfUnresolvedPairs':sorted(unk),'sourceAabbCandidates':aa,'skipped':s,'missingFaces':[list(x)for x in sorted(missing)[:50]],'newFaces':[list(x)for x in sorted(new)[:50]],'extraNodes':np.setdiff1d(np.arange(len(W)),I).tolist()}
 rows.append(rec);print('SKIPPED_DIAG',json.dumps(rec,default=lambda x:x.item()),flush=True)
(O/'receipt.json').write_text(json.dumps({'scope':'Source skipped TetGen faces and incomplete output diagnostic; no invalid volume accepted; exact source remains intact.', 'rows':rows,'releaseReady':False},indent=2,default=lambda x:x.item()))
