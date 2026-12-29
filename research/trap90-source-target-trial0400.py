"""Source-local clavicle-transport target: harmonic displacement on exact
native source graph, all prior fixed pins held. Targets only rays actually
covered by neutral trapezius; stock's coverage not an optimization target.
Static 90° research, line search with shape gate; no release."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.sparse import coo_matrix,diags
from scipy.sparse.csgraph import dijkstra
from scipy.sparse.linalg import spsolve
R=Path('research');s=(R/'four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'four90 source helper','exec'))
O=Path('/tmp/shoulder0400');X,Y,F,C=reg['trap'];E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));assert L.min()>0 and A0.min()>0
q=np.load(O/'source-ray-targets0400.npz');ray=json.load(open(O/'source-ray0400.json'))['rows']
j=np.array([i for i,k in enumerate(q['row']) if ray[k]['bone']=='clavicle' and ray[k]['neutralFirstCrossMm']<=20]);assert len(j)==52
tri=q['tri'][j];bary=q['bary'][j];targets=q['target'][j];diff=q['diff'][j];core=np.unique(tri);n=len(X)
# Each target is a source barycentric point transported by the exact original clavicular rigid pose.
assert np.max(N(np.einsum('ij,ijk->ik',bary,Y[tri])+diff-targets))<1e-9
G=coo_matrix((np.r_[L,L],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(n,n)).tocsr()
dist=dijkstra(G,directed=False,indices=core,min_only=True)
def volume(z):
 z=z-z.mean(0);return float(np.einsum('ij,ij->i',z[F[:,0]],np.cross(z[F[:,1]],z[F[:,2]])).sum()/6)
vol0=volume(X)
def metric(z):
 e=N(z[E[:,1]]-z[E[:,0]])/L;a=N(np.cross(z[F[:,1]]-z[F[:,0]],z[F[:,2]]-z[F[:,0]]))/A0
 return e,a,{'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((a<.5)|(a>2)).sum()),'volumeRatio':volume(z)/vol0}
e0,a0,base=metric(Y);bad0=(e0<.5)|(e0>2);r={'scope':__doc__,'targets':len(j),'targetMedianMm':float(np.median(N(diff))),'baseline':base,'candidates':[],'releaseReady':False}
for radius in [8.,14.,22.]:
 ids=np.flatnonzero((dist<=radius)&~C);m=len(ids);mv=np.full(n,-1,int);mv[ids]=np.arange(m)
 # Dirichlet energy = sum weighted squared displacement differences.
 ii=E[:,0];jj=E[:,1];a=mv[ii];b=mv[jj];w=1/L;rows=[];cols=[];vals=[]
 for z in [a,b]:
  k=z>=0;rows.extend(z[k].tolist());cols.extend(z[k].tolist());vals.extend(w[k].tolist())
 k=(a>=0)&(b>=0);rows.extend(a[k].tolist()+b[k].tolist());cols.extend(b[k].tolist()+a[k].tolist());vals.extend((-w[k]).tolist()*2)
 Lmat=coo_matrix((vals,(rows,cols)),shape=(m,m)).tocsr()
 # Soft point correspondence, fixed vertex contributions are exactly zero.
 T=mv[tri];ok=T>=0;rr=np.broadcast_to(np.arange(len(tri))[:,None],tri.shape);Q=coo_matrix((bary[ok],(rr[ok],T[ok])),shape=(len(tri),m)).tocsr()
 for lam in [.1,1.,10.]:
  mat=Q.T@Q+lam*Lmat+diags(np.full(m,1e-6));z=spsolve(mat,Q.T@diff);D=np.zeros_like(Y);D[ids]=z;assert not D[C].any()
  full=N(D).max();initial=np.median(N(diff))
  detail=[]
  for scale in [1, .5,.25,.125,.0625,.03125,.015625,.0078125]:
   Z=((Y+scale*D)*S).astype('<f4').astype(float)/S;assert np.array_equal(Z[C],Y[C]);e,a,met=metric(Z);newEdge=int((((e<.5)|(e>2))&~bad0).sum())
   where=np.flatnonzero((Z!=Y).any(1));res=np.median(N(np.einsum('ij,ijk->ik',bary,Z[tri])-targets))
   detail.append({'scale':scale,'newEdgeBadComparedToBase':newEdge,'metrics':met,'changed':len(where),'maxMoveMm':float(N(Z-Y).max()),'medianTargetResidualMm':float(res)})
  feasible=[p for p in detail if p['newEdgeBadComparedToBase']==0 and p['metrics']['areaBad']==0 and .95<=p['metrics']['volumeRatio']<=1.05]
  row={'radiusMm':radius,'regularization':lam,'active':m,'fullMaxMoveMm':float(full),'initialTargetResidualMm':float(initial),'scales':detail,'shapeGateBest':feasible[0]if feasible else None}
  if feasible:
   z=feasible[0];Z=((Y+z['scale']*D)*S).astype('<f4').astype(float)/S;where=np.flatnonzero((Z!=Y).any(1));file=O/f'transport-r{int(radius)}-l{lam:g}-0400.npz';np.savez_compressed(file,index=where.astype('<u4'),position=(Z[where]*S).astype('<f4'));row['deltaFile']=file.name;row['deltaSHA']=H(file.read_bytes())
  r['candidates'].append(row);print(json.dumps({k:v for k,v in row.items() if k!='scales'}),flush=True);(O/'transport-trials0400.json').write_text(json.dumps(r,indent=2))
