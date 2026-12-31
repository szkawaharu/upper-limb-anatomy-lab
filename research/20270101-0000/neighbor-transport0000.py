"""Transport static 135 shared field to the measured nearby 134.5 pose.
Multiple regular correction charts satisfy exact unchanged owner supports.
Independent rational material, owner and contact gates still required.
Not continuous-motion proof or public fallback replacement."""
from pathlib import Path
import json,numpy as np,sys,hashlib,itertools
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
D=Path('../grid1400');G=Path('../grid0000');S=.00555;sr=json.load(open('/tmp/stock-neighbor0000/receipt.json'));assert sr['allPassed'];rig={p['angle']:p['meta']['bones']for p in sr['poses']};H=lambda x:hashlib.sha256(x).hexdigest()
base=sys.argv[1] if len(sys.argv)>1 else 'direct-broad-normal0000';z=np.load(D/(base+'.npz'));Y=z['field'];n=z['n'];h=float(z['step']);N=len(Y);C=np.indices(tuple(n)).reshape(3,-1).T;X=C*h+z['lo'];pinS=z['pinScapula'];pinH=z['pinHumerus'];pins=np.union1d(pinS,pinH);assert len(pins)==len(pinS)+len(pinH)
def tx(k,X,a):
 r=rig[a][k];return Rotation.from_quat(r['q']).apply(X-np.asarray(r['rest'])/S)+np.asarray(r['p'])/S
def delta(k,Y):
 a=rig[135][k];b=rig[134.5][k];v=Rotation.from_quat(a['q']).inv().apply(Y-np.array(a['p'])/S)+np.array(a['rest'])/S;return tx(k,v,134.5)
for k,p in [('scapula',pinS),('humerus',pinH)]:assert np.max(abs(Y[p]-tx(k,X[p],135)))<1e-10
desired=np.empty_like(Y);desired[pinS]=tx('scapula',X[pinS],134.5);desired[pinH]=tx('humerus',X[pinH],134.5)
free=np.setdiff1d(np.arange(N),pins);idx=np.arange(N).reshape(tuple(n));ee=[]
for ax in range(3):
 a=[slice(None)]*3;b=a.copy();a[ax]=slice(None,-1);b[ax]=slice(1,None);ee.append(np.c_[idx[tuple(a)].ravel(),idx[tuple(b)].ravel()])
e=np.concatenate(ee);i,j=e.T;adj=coo_matrix((np.ones(2*len(e)),(np.r_[i,j],np.r_[j,i])),shape=(N,N)).tocsr();L=diags(np.asarray(adj.sum(1)).ravel())-adj;fac=splu(L[free][:,free].tocsc());w=np.zeros(N);w[pinH]=1;w[free]=fac.solve(-L[free][:,pins]@w[pins]);assert w.min()>-1e-8 and w.max()<1+1e-8
A=delta('scapula',Y);B=delta('humerus',Y);rs=Rotation.from_quat(rig[134.5]['scapula']['q'])*Rotation.from_quat(rig[135]['scapula']['q']).inv();rh=Rotation.from_quat(rig[134.5]['humerus']['q'])*Rotation.from_quat(rig[135]['humerus']['q']).inv();mid=Rotation.from_rotvec((rh*rs.inv()).as_rotvec()*.5)*rs
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);ia,ib=tetra_edges(n)
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
rows=[]
for mode,Q,T in [('weighted',(1-w[:,None])*A+w[:,None]*B,mid.as_matrix()@z['referenceRotation']),('scapula',A,rs.as_matrix()@z['referenceRotation']),('humerus',B,rh.as_matrix()@z['referenceRotation']),('midrigid',mid.apply(Y-Y.mean(0))+.5*(A.mean(0)+B.mean(0)),mid.as_matrix()@z['referenceRotation'])]:
 corr=np.zeros_like(Q);corr[pins]=desired[pins]-Q[pins];corr[free]=fac.solve(-L[free][:,pins]@corr[pins]);U=Q+corr;U[pins]=desired[pins]
 a=J(U,ia,ib,h);m=met(a);p=T.T@a;ev=np.linalg.eigvalsh((p+p.transpose(0,2,1))*.5)[:,0];m.update(monoMin=float(ev.min()),monoBad=int((ev<.005).sum()))
 tag=f'{base}-neighbor134p5-{mode}0000';d={k:z[k]for k in z.files};d.update(field=U,referenceRotation=T);np.savez_compressed(D/(tag+'.npz'),**d)
 row=dict(tag=tag,mode=mode,metrics=m,ownerExact=bool(np.array_equal(U[pins],desired[pins])),ownerNodes=len(pins),maxPoseDeltaMm=float(np.linalg.norm(U-Y,axis=1).max()),maxHarmonicCorrectionMm=float(np.linalg.norm(corr,axis=1).max()),fileSHA=H((D/(tag+'.npz')).read_bytes()),releaseReady=False);rows.append(row);print(tag,m,flush=True)
(G/(base+'-neighbor-screen0000.json')).write_text(json.dumps(dict(scope=__doc__,base=base,measuredRigAngles=[135,134.5],rows=rows,releaseReady=False),indent=2))
