"""Same H24 lattice over six actual measured upper-limb poses. Scale
the high-elevation trial's free material displacement, then smoothly lift
to exact actual clavicle/trunk owner-node transforms. Numerical pose
scaffold only: no claim of nonlinear continuum, contact or accepted
anatomical movement. Measure all original true pins and ambient material."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,importlib.util,time
from scipy.spatial.transform import Rotation
from scipy.sparse import diags
from scipy.sparse.linalg import splu
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
t=load('t','research/20261231-1400/trap-grid-screen1400.py');ar=load('ar','research/20261231-1000/component-grid-area1000.py');g=t.g;D=t.D;X=t.X;C=t.C;S=t.S;H=t.H;ts=time.time()
label='trap-ambient-h24-p001-w0-boneguard-neighbor';z=np.load(D/(label+'.npz'));lo,n,h,Y=z['lo'],z['n'],float(z['step']),z['field'];node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;pa=z['pinTrunk'];pb=z['pinClavicle'];fixed=np.sort(np.r_[pa,pb]);free=np.setdiff1d(np.arange(len(node)),fixed);ia,ib=g.tetra_edges(n);K=g.graph(ia,ib,len(node));B=K[free][:,fixed];fac=splu((K[free][:,free]+diags(np.full(len(free),1e-7))).tocsc());j,w=g.weights(X,lo,n,h)
rr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));rig={p['angle']:p['meta']['bones']for p in rr['poses']};ax=Rotation.from_quat(rig[135]['clavicle']['q']).as_rotvec();rows=[]
for angle in [0,30,60,90,135,171]:
 r=rig[angle]['clavicle'];rot=Rotation.from_quat(r['q']);rv=rot.as_rotvec();u=float(np.clip(rv@ax/(ax@ax),0,1));target=lambda x:rot.apply(x-np.array(r['rest'])/S)+np.array(r['p'])/S;lift=node.copy();lift[pb]=target(node[pb]);a=node+u*(Y-node);delta=lift[fixed]-a[fixed];a[fixed]=lift[fixed];a[free]+=fac.solve(-B@delta);
 if angle in [135,171]:
  assert r==rig[135]['clavicle'];a=Y.copy()
 ref=Rotation.from_rotvec(.5*rv).as_matrix();A=g.J(a,ia,ib,h);mat=ar.met(A);Z=ref.T@A;v=np.linalg.eigvalsh((Z+Z.transpose(0,2,1))*.5)[:,0]
 pos=(np.einsum('ij,ijk->ik',w,a[j])*S).astype('<f4');want=(X*S).astype('<f4');want[C==2]=(target(X[C==2])*S).astype('<f4');assert np.array_equal(pos[C!=0],want[C!=0])
 shape=('trap-sampled-'+str(angle));f=D/(shape+'.npz');q={'angle':angle,'artificialScale':u,'material':mat,'monoMin':float(v.min()),'monoBad':int((v<.012).sum()),'ownerFloat32Exact':True,'maxRawMovedMm':float(np.linalg.norm(pos.astype(float)/S-X,axis=1).max()),'releaseReady':False}
 if not(mat['badTets']or q['monoBad']):
  np.savez_compressed(f,lo=lo,n=n,step=h,field=a,referenceRotation=ref,position=pos,pinTrunk=pa,pinClavicle=pb);q.update({'fieldSHA':H(a.tobytes()),'fileSHA':H(f.read_bytes()),'positionSHA':H(pos.tobytes())})
 if angle in [135,171]:assert np.array_equal(a,Y)
 rows.append(q);print(q,flush=True)
(D/'trap-sampled-chart1400.json').write_text(json.dumps({'scope':__doc__,'sourceSHA':t.r['sourceRestSHA'],'anchorFieldSHA':H(Y.tobytes()),'rows':rows,'seconds':time.time()-ts,'releaseReady':False},indent=2))
