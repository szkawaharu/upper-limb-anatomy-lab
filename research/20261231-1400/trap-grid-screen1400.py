"""Research upper trapezius high-elevation common material chart screen.
Uses exactly the recovered original source and fixed trunk/clavicle
owner identities, and measured 135-degree rig. Strong node locks are
sufficient but can overconstrain. Full ambient material bounds remain
unchanged; no new attachment, shape or release claim."""
from pathlib import Path
import numpy as np, json, hashlib, gzip, itertools, importlib.util
from scipy.spatial.transform import Rotation
from scipy.spatial.distance import cdist
D=Path('../grid1400');P=D/'trap';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
r=json.load(open(P/'trap-compare-manifest.json'));X=np.fromfile(P/'trap-rest-mm.f64','<f8').reshape(-1,3);F=np.fromfile(P/'trap-faces.u32','<u4').reshape(-1,3);C=np.fromfile(P/'trap-owner.u8','u1');assert H(X.tobytes())==r['sourceRestSHA'] and H(F.tobytes())==r['facesSHA'] and H(C.tobytes())==r['classesSHA']
rr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));assert rr['allPassed'];rig=next(x['meta']['bones']for x in rr['poses']if x['angle']==135)['clavicle'];rot=Rotation.from_quat(rig['q']);transform=lambda x:rot.apply(x-np.array(rig['rest'])/S)+np.array(rig['p'])/S
target=np.fromfile(D/'trap-extra/ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3);Y=target.astype(float)/S;assert np.array_equal(target[C==1],(X[C==1]*S).astype('<f4'))and np.array_equal(target[C==2],(transform(X[C==2])*S).astype('<f4'))
# Reuse previous common-grid barycentric definition without mutating its inputs.
sp=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(sp);sp.loader.exec_module(g)
def grid(h,phase):
 phase=np.asarray(phase)*h/2;lo=np.floor((X.min(0)-phase)/h)*h+phase-h;hi=np.ceil((X.max(0)-phase)/h)*h+phase+h;n=np.rint((hi-lo)/h).astype(int)+1;nod=np.indices(tuple(n)).reshape(3,-1).T*h+lo;j,w=g.weights(X,lo,n,h);pa=np.unique(j[(C[:,None]==1)&(w>1e-12)]);pb=np.unique(j[(C[:,None]==2)&(w>1e-12)]);over=np.intersect1d(pa,pb);return lo,n,nod,j,w,pa,pb,over
if __name__=='__main__':
 rows=[]
 for h in [24.,16.,12.,8.,6.]:
  for phase in itertools.product([0,1],repeat=3):
   lo,n,nod,j,w,pa,pb,over=grid(h,phase);q={'h':h,'phase':phase,'nodes':len(nod),'pinNodesTrunk':len(pa),'pinNodesClavicle':len(pb),'overlap':len(over),'maxTrunkNodeIdentityVsClavicleMm':float(np.linalg.norm(transform(nod[over])-nod[over],axis=1).max(initial=0))};d0=cdist(nod[pa],nod[pb]);d1=cdist(nod[pa],transform(nod[pb]));ok=d0>0;rat=d1[ok]/d0[ok];q.update(mandatoryCrossMin=float(rat.min()),mandatoryCrossMax=float(rat.max()),crossBadOver2=int((rat>2).sum()),crossBadUnder05=int((rat<.5).sum()));rows.append(q)
 print('owner distances',np.linalg.norm(transform(X[C==2])-X[C==2],axis=1).min(),np.linalg.norm(transform(X[C==2])-X[C==2],axis=1).max(),flush=True)
 for h in [24.,16.,12.,8.,6.]:
  print(h,sorted([r for r in rows if r['h']==h],key=lambda x:(x['overlap'],x['nodes']))[:3],flush=True)
 (D/'trap-grid-screen1400.json').write_text(json.dumps({'scope':__doc__,'sourceSHA':r['sourceRestSHA'],'facesSHA':r['facesSHA'],'ownerSHA':r['classesSHA'],'targetSHA':H(target.tobytes()),'angle':135,'rig':rig,'rows':rows,'releaseReady':False},indent=2))
