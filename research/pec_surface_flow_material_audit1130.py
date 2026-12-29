"""Single raw closed abdominal pectoralis material continuation, fixed original insertion.
Soft source-weight-squared target is explicitly diagnostic. Static numerical continuation,
not a joint-angle/clinical solution; actual bone and chest/lat contact independently checked.
"""
from pathlib import Path as P
import numpy as np,json,hashlib,time,re,vtk
from scipy.spatial.transform import Rotation,Slerp
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from determinant_guard0930 import determinant_coefficients,positive_segment,optimize_guarded,EPS
from surface_shape_barrier0900 import SurfaceShapeBarrier
from fixed_neighbor_support1030 import FixedSurfaceSupport
from bone_obstacle0900 import BoneObstacle
R=P('/tmp/v077-1100/modules');D=P('/tmp/v077-1030/gap');G=P('/tmp/v077-1030/pec');O=P('/tmp/v077-1100/abd-fixed');O.mkdir(parents=True,exist_ok=True)
r=json.load(open(D/'receipt.json'));fr=next(x for x in r['frames']if x['pose']['tag']=='plane90');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
q=np.load(G/'v60PecAbd/source-raw-and-lift.npz');t=np.load(G/'v60PecAbd/component0-exact-tets.npz')
V=q['positionsMm'];F=q['faces'].astype(int);W=t['nodesMm'];E=t['elements'].astype(int);I=t['boundaryIndices'].astype(int);wt=t['restVolume'];weights=q['weights'];pin=q['rawFixed0']|q['rawFixed1']
assert len(V)==3775 and len(F)==7546 and len(E)==14033 and int(pin.sum())==372 and int(q['rawFixed0'].sum())==0
assert np.max(abs(W[I]-V))<1e-8 and len(np.unique(I))==len(V)
P0=I[pin];free=np.setdiff1d(np.arange(len(W)),P0)
def tensor(X):return np.stack([X[E[:,i]]-X[E[:,0]]for i in (1,2,3)],axis=2)
inv=np.linalg.inv(tensor(W));assert np.all(wt>0)
def deform(X):return tensor(X)@inv
B=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=wt[:,None,None]*np.einsum('nik,njk->nij',B,B)
rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
mass=np.zeros(len(W));np.add.at(mass,E.ravel(),np.repeat(wt/4,4))
soft=.015*mass;Hf=splu((K[free][:,free]+diags(np.maximum(soft[free],1e-8))).tocsc());Kp=K[free][:,P0]
qH=fr['prep']['bones']['humerus'];rot=Slerp([0,1],Rotation.from_quat([[0,0,0,1],qH['q']]));p0=np.array(qH['rest'])/s;p1=np.array(qH['p'])/s
def rig(a):return rot([a])[0],p0+a*(p1-p0)
def pinTarget(a):
 Q,p=rig(a);return Q.apply(W[P0]-p0)+p
def qmul(a,b):
 a=np.asarray(a);b=np.asarray(b);v=np.cross(a[...,:3],b[...,:3])+a[...,:3]*b[...,3,None]+b[...,:3]*a[...,3,None];w=a[...,3]*b[...,3]-(a[...,:3]*b[...,:3]).sum(-1);return np.concatenate((v,w[...,None]),axis=-1)
def target(a):
 Q,p=rig(a);qr=Q.as_quat();qr=qr if qr[3]>=0 else -qr;tr=p-Q.apply(p0);dual=.5*qmul(np.r_[tr,0.],qr)
 w=weights**2;q=(1-w[:,None])*np.array([0,0,0,1])+w[:,None]*qr;d=w[:,None]*dual;n=np.linalg.norm(q,axis=1);q/=n[:,None];d/=n[:,None];c=q.copy();c[:,:3]*=-1
 X=W.copy();X[I]=Rotation.from_quat(q).apply(V)+2*qmul(d,c)[:,:3];X[P0]=pinTarget(a);return X
src=(R/'procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'pair helper','exec'))
AT=P('/workspace/scratch/b4651699ace7/user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
d={'name':'originalPecAbd','V':V,'F':F,'vid':I,'pin':pin};shape=SurfaceShapeBarrier(d)
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
obstacles=[]
for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:obstacles.append(BoneObstacle(d,Bone(fn,fr['prep']['bones'][k]),fr['prep']['bones'][k],k))
manifest=json.loads((R/'bone-manifest.json').read_text())
for e in manifest:
 if e['id'] not in ([f'R{i}'for i in range(3,10)]+[f'cartR{i}'for i in range(3,8)]+['sternalBody','xiphoid','manubrium']):continue
 obstacles.append(BoneObstacle(d,Bone(e['file'],identity),identity,e['id']))
def load(x,dt='<f4'):
 b=(D/x['path']).read_bytes();assert H(b)==x['sha'];return np.frombuffer(b,dt).copy()
neighbors=[]
for row in fr['pose']['targetRows']:
 if row['id']=='v60PecAbd':continue
 B0=load(row['rest']).reshape(-1,3).astype(float)/s;B1=load(row['positions']).reshape(-1,3).astype(float)/s;BF=load(row['faces'],'<u4').reshape(-1,3).astype(int)
 # Actual neighboring surfaces, interpolated only for the numerical construction.
 d['Y']=target(1)[I];neighbors.append(FixedSurfaceSupport(d,B0,B1,BF,row['id'],enumerate_pairs,sat))
mu=1.;bulk=100.;bandLam=150.;pre=np.sqrt(np.maximum(K.diagonal()[free]*(mu+(bulk+bandLam)*.06)+soft[free]+mass[free]*20,1e-6))
def metrics(X,a):
 J=np.linalg.det(deform(X));A=X[I][F];Ar=np.linalg.norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]),axis=1)/2/shape.a0;ER=np.linalg.norm(X[shape.E[:,1]]-X[shape.E[:,0]],axis=1)/shape.len0
 return {'a':a,'nonpositive':int((J<=0).sum()),'minJ':float(J.min()),'maxJ':float(J.max()),'bandOut':int(((J<.5)|(J>2)).sum()),'bandOutVolumeFrac':float(wt[(J<.5)|(J>2)].sum()/wt.sum()),'totalVolumeRatio':float(wt@J/wt.sum()),'areaBad':int(((Ar<.5)|(Ar>2)).sum()),'edgeBad':int(((ER<.5)|(ER>2)).sum()),'pinErrorMm':float(np.max(np.linalg.norm(X[P0]-pinTarget(a),axis=1)))}
def checkpoint(X,a,phase,logs):
 np.savez_compressed(O/'checkpoint.npz',nodesMm=X,elements=E,sourceBoundaryIndices=I,phase=phase,a=a)
 (O/'progress.json').write_text(json.dumps({'scope':__doc__,'rows':logs,'checkpointSHA':H((O/'checkpoint.npz').read_bytes()),'releaseReady':False},indent=2))

from pathlib import Path
G=Path('/tmp/v077-1130/fixed-surface-flow');O=Path('/tmp/v077-1130/surface-flow-material-audit');O.mkdir(exist_ok=True)
fr0=json.load(open(G/'receipt.json'));rows=[]
for r in fr0['rows']:
 z=next(z for z in r['sets']if z['raw']and z['id']=='v60PecAbd');f=G/z['file'];assert H(f.read_bytes())==z['sha256'];q=np.load(f);assert np.array_equal(q['faces'],F);X=W.copy();X[I]=q['positionsMm'];m=metrics(X,1.);m['name']=r['name'];m['negativeRestVolumeFrac']=float(wt[np.linalg.det(deform(X))<=0].sum()/wt.sum());m['bones']=[b.measure(X,1.)for b in obstacles];rows.append(m);print(json.dumps(m),flush=True)
(O/'receipt.json').write_text(json.dumps({'rows':rows,'releaseReady':False},indent=2))

