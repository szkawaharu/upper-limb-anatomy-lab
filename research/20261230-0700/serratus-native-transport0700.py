"""Research: exact previously checked native serratus 90 endpoints
transported to original p90 86/87 bone poses via smooth source weight
field. All existing research attachment classes held exactly.
Compare source-native topology and shape, not a finished motion field."""
import numpy as np,json,hashlib
from pathlib import Path
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
from scipy.sparse.csgraph import dijkstra,connected_components
S=.00555;N=lambda a:np.linalg.norm(a,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();R=Path('research');D=Path('../results')
s=R/'20261229-1730/serratus-exact-restore-native1730.npz';assert H(s.read_bytes())=='4d36ba3b97c5760de884b27aaf8b85a8c66dd54b2b9007c4b6558827fda44d7f';q=np.load(s);X=q['restF32'].astype(float)/S;F=q['faces'].astype(int);C=q['classes'];assert (C!=0).sum()==1675;print('source classes',np.bincount(C))
rig=json.load(open('/tmp/native-lat-field0200/expected-bones.json'));lo=json.load(open(D/'rig-stock86-87.json'));rig.update(lo)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Le=N(X[E[:,1]]-X[E[:,0]]);Ae=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));assert Le.min()>0 and Ae.min()>0
a,b=E.T;G=coo_matrix((np.r_[Le,Le],(np.r_[a,b],np.r_[b,a])),shape=(len(X),len(X))).tocsr();num,lab=connected_components(G,directed=False);print('components',num)
# harmonic weights source graph, no new constraint nodes. Components without
# pinned owner use trunk-only or nearest source pin diagnostic; record separately.
d0=dijkstra(G,indices=np.flatnonzero(C==1),directed=False,min_only=True);d1=dijkstra(G,indices=np.flatnonzero(C==2),directed=False,min_only=True)
wgeo=np.divide(d0,d0+d1,out=np.zeros(len(X)),where=np.isfinite(d0+d1));wgeo[np.isinf(d0)&np.isfinite(d1)]=1.;wgeo[C==1]=0;wgeo[C==2]=1
weights=1/np.maximum(Le,.05);K=coo_matrix((np.r_[weights,weights],(np.r_[a,b],np.r_[b,a])),shape=(len(X),len(X))).tocsr();L=diags(np.asarray(K.sum(1)).ravel())-K
free=np.flatnonzero(C==0);w=wgeo.copy();M=L[free][:,free]+diags(np.full(len(free),1e-8));rhs=-L[free][:,C==2].sum(1).A1
w[free]=spsolve(M,rhs);w=np.clip(w,0,1);w[C==1]=0;w[C==2]=1
center=X.mean(0);t=X[F]-center;v0=float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6)
def metric(v):
 v=v.astype(float)/S;er=N(v[E[:,1]]-v[E[:,0]])/Le;ar=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/Ae;t=v[F]-center;vol=np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6/v0
 return {'edgeBad':int(((er<.5)|(er>2)).sum()),'faceBad':int(((ar<.5)|(ar>2)).sum()),'vol':float(vol),'edgeRange':[float(er.min()),float(er.max())],'faceRange':[float(ar.min()),float(ar.max())]}
out={'scope':__doc__,'sourceSHA':H(s.read_bytes()),'sourceComponents':num,'sourceClasses':np.bincount(C).tolist(),'weightsSHA':H(w.tobytes()),'rows':[],'releaseReady':False}
for kind,path in [('bone-final',R/'20261229-1800/serratus-bone-flow-final-recovery1800.npz'),('contact',R/'20261229-1830/serratus-contact90-recovery1830.npz')]:
 v0raw=np.load(path)['positionsF32'];V0=v0raw.astype(float)/S;assert np.array_equal(v0raw[C==1],q['restF32'][C==1]);b0=rig['90']['scapula'];r0=Rotation.from_quat(b0['q']);p0=np.array(b0['p'])/S;rest=np.array(b0['rest'])/S
 for ang in [87,86]:
  b1=rig[str(ang)]['scapula'];rr=Rotation.from_quat(b1['q']);p1=np.array(b1['p'])/S;delta=rr.apply(r0.inv().apply(V0-p0))+p1-V0
  for name,ww in [('harmonic',w),('geodesic-smooth',wgeo*wgeo*(3-2*wgeo)),('geodesic',wgeo)]:
   V=V0+ww[:,None]*delta;V[C==1]=X[C==1];V[C==2]=rr.apply(X[C==2]-rest)+p1;raw=(V*S).astype('<f4');assert np.array_equal(raw[C==1],q['restF32'][C==1]);file=D/f'serratus-{kind}-{name}-{ang}0700.npz';np.savez_compressed(file,positionsF32=raw,classes=C,faces=F.astype('<u4'),restF32=q['restF32'])
   met=metric(raw);row={'kind':kind,'sourceEndpointSHA':H(path.read_bytes()),'method':name,'angle':ang,'candidateSHA':H(file.read_bytes()),'file':file.name,'maxMoveMm':float(N(raw.astype(float)/S-V0).max()),**met};out['rows'].append(row);print(row,flush=True)
(D/'serratus-native-transport0700.json').write_text(json.dumps(out,indent=2))
