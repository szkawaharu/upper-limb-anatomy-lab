"""Source local 52 rays fit a coherent rigid patch transform rather than
independent vertex pulls. Smooth source-geodesic decay to existing pins
and untouched outside patch. Static diagnostic; strict shape/contact
requirements unchanged."""
from pathlib import Path
import json,numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial.transform import Rotation
R=Path('research');s=(R/'four90-pair0330.py').read_text();exec(compile(s[:s.index("res={'scope'")],'four90 source helper','exec'))
O=Path('/tmp/shoulder0400');X,Y0,F,C=reg['trap'];q0=np.load(O/'trap-edge-guarded-0.75-0400.npz');Y=Y0.copy();Y[q0['index']]=q0['position'].astype(float)/S
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L0=N(X[E[:,1]]-X[E[:,0]]);A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
def vol(p):
 p=p-p.mean(0);return float(np.einsum('ij,ij->i',p[F[:,0]],np.cross(p[F[:,1]],p[F[:,2]])).sum()/6)
vol0=vol(X)
def metric(v):
 e=N(v[E[:,1]]-v[E[:,0]])/L0;a=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A0
 return {'edgeBad':int(((e<.5)|(e>2)).sum()),'areaBad':int(((a<.5)|(a>2)).sum()),'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'volumeRatio':vol(v)/vol0}
assert metric(Y)['edgeBad']==metric(Y)['areaBad']==0
q=np.load(O/'source-ray-targets0400.npz');r=json.load(open(O/'source-ray0400.json'))['rows'];j=np.array([i for i,k in enumerate(q['row'])if r[k]['bone']=='clavicle' and r[k]['neutralFirstCrossMm']<=20]);assert len(j)==52
tri=q['tri'][j];bary=q['bary'][j];T=q['target'][j];P=np.einsum('ij,ijk->ik',bary,Y[tri]);center=P.mean(0);target=T.mean(0);U,sv,Vt=np.linalg.svd((P-center).T@(T-target));rot=Vt.T@U.T
if np.linalg.det(rot)<0:Vt[-1]*=-1;rot=Vt.T@U.T
rv=Rotation.from_matrix(rot).as_rotvec();shift=target-center
core=np.unique(tri);G=coo_matrix((np.r_[L0,L0],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X))).tocsr();d0=dijkstra(G,directed=False,indices=core[~C[core]],min_only=True);df=dijkstra(G,directed=False,indices=np.flatnonzero(C),min_only=True)
def smooth(a):a=np.clip(a,0,1);return a*a*(3-2*a)
def candidate(radius,near,scale,mode):
 support=smooth(1-d0/radius);weights=(support*smooth(df/near))*scale;weights[C]=0;ix=np.flatnonzero(weights>0);Z=Y.copy()
 if mode=='rigid':Z[ix]=Rotation.from_rotvec(weights[ix,None]*rv).apply(Y[ix]-center)+center+weights[ix,None]*shift
 else:Z[ix]=Y[ix]+weights[ix,None]*shift
 Z=(Z*S).astype('<f4').astype(float)/S;assert np.array_equal(Z[C],Y0[C]);return Z
out={'scope':__doc__,'initialMedianMm':float(np.median(N(P-T))),'rigidFitMedianMm':float(np.median(N((P-center)@rot.T+target-T))),'fitRotationDeg':float(N(rv)*180/np.pi),'fitShiftMm':shift.tolist(),'singularValues':sv.tolist(),'rows':[],'releaseReady':False}
best=None
for mode in ['rigid','translation']:
 for rad in [12.,20.,30.]:
  for near in [3.,6.,10.]:
   for scale in [.125,.25,.5,.75,1.]:
    Z=candidate(rad,near,scale,mode);m=metric(Z);rr=np.median(N(np.einsum('ij,ijk->ik',bary,Z[tri])-T));row={'mode':mode,'radiusMm':rad,'pinBlendMm':near,'scale':scale,'targetMedianMm':float(rr),'maxMoveMm':float(N(Z-Y).max()),'metrics':m}
    out['rows'].append(row)
    # Keep best fit among low violation candidates for local shape projection;
    # selection is research only, shape criteria not lowered.
    if scale>=.25:
     k=(m['edgeBad']+m['areaBad']+10000*int(not .95<=m['volumeRatio']<=1.05),float(rr))
     if best is None or k<best[0]:best=(k,row,Z)
(O/'rigidpatch0400.json').write_text(json.dumps(out,indent=2))
good=[r for r in out['rows']if r['metrics']['edgeBad']==r['metrics']['areaBad']==0 and .95<=r['metrics']['volumeRatio']<=1.05]
print('total',len(out['rows']),'shape feasible',len(good),'best feasible',min(good,key=lambda r:r['targetMedianMm'])if good else None,flush=True)
print('lowest violation at >=.25',best[1],flush=True)
# Research candidates: best shape-feasible, best residual with few violations, and best full fit.
chosen=[]
for tag,rec in [('shape',min(good,key=lambda r:r['targetMedianMm'])if good else None),('leastviol',best[1]),('target',min(out['rows'],key=lambda r:r['targetMedianMm']))]:
 if rec is None:continue
 Z=candidate(rec['radiusMm'],rec['pinBlendMm'],rec['scale'],rec['mode']);ix=np.flatnonzero((Z!=Y0).any(1));p=O/f'rigidpatch-{tag}-0400.npz';np.savez_compressed(p,index=ix.astype('<u4'),position=(Z[ix]*S).astype('<f4'));chosen.append({'tag':tag,'recipe':rec,'file':p.name,'deltaSHA':H(p.read_bytes())})
out['chosen']=chosen;(O/'rigidpatch0400.json').write_text(json.dumps(out,indent=2));print(json.dumps(chosen),flush=True)
