"""Research volume-preserving relative-to-stock cylindrical twist about
the actual measured humerus axis. phi depends only on radius/axial position,
not azimuth; exact smooth support excludes original owner pins of all three
deltoids. This is not a validated tissue model or absolute det/contact pass."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.optimize import lsq_linear
R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0700/results');D=Path('work0330');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1)
a=135;kinds=['v60DeltAnt','v60DeltMid','v60DeltPost'];parts=[]
rig=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));b=next(x['bones']['humerus']for x in rig['stockFrames']if x['angle']==a and x['yaw']==315);rot=Rotation.from_quat(b['q']);pivot=np.array(b['p'])/S
# Axis from the exact immutable bone surface principal long direction.
p=Path('/tmp/atlas0530/FMA23130.stl');raw=p.read_bytes();atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);assert H(raw)==next(x['sha256']for x in atlas['verified']if x['id']=='FMA23130')
dtype=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v=np.frombuffer(raw,dtype=dtype,offset=84,count=int.from_bytes(raw[80:84],'little'))['v'].astype(float).reshape(-1,3);v=np.unique(v,axis=0);Xb=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];cr=np.mean(Xb,0);_,_,vt=np.linalg.svd(Xb-cr,full_matrices=False);axis=rot.apply(vt[0]);axis/=N(axis);print('axis',axis,'pivot',pivot,flush=True)
for k in kinds:
 q=np.fromfile(R.parent/f'{k}-135.f32','<f4').reshape(-1,3);x=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;f=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4');pin=(w==0)|(w==1);qmm=q.astype(float)/S;d=qmm-pivot;z=d@axis;r=d-z[:,None]*axis;rad=N(r);uv=np.c_[rad,z];parts.append(dict(k=k,Q=q,Qmm=qmm,X=x,F=f,pin=pin,r=r,z=z,uv=uv))
pins=np.concatenate([p['uv'][p['pin']]for p in parts]);tree=cKDTree(pins);mid=parts[1];ct=json.load(open('work0630/results/contour-target0630.json'));ids=np.array(list(map(int,ct['targetVertexWeights'])),int);weights=np.array([float(ct['targetVertexWeights'][str(i)])for i in ids]);right=np.array(ct['rightVector']);Vtarget=np.fromfile('work0600/render-payload/v60DeltMid-135-stockfit0600.f32','<f4').reshape(-1,3).astype(float)/S;dt=Vtarget-mid['Qmm'];tangent=np.cross(axis,mid['r'])
# Directional angular target, least squares projection of previously visible
# improved but rejected global chart displacement. No bone/owner change.
ang=np.sum(dt*tangent,axis=1)/np.maximum(np.sum(tangent*tangent,axis=1),1e-8)
alluv=np.concatenate([p['uv']for p in parts]);vis=json.load(open('work0530/results/visible-boundary0530.json'))
def metrics(p,Y):
 X=p['X'];F=p['F'];E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
 def shape(v):return N(v[E[:,1]]-v[E[:,0]])/L,N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A
 e0,a0=shape(p['Qmm']);e,a=shape(Y);b0=np.r_[e0,a0];g=np.r_[e,a];bad=(g<.5)|(g>2);new=bad&((b0>=.5)&(b0<=2));worse=np.maximum(np.minimum(.5,b0)-g,0)+np.maximum(g-np.maximum(2,b0),0);vv=np.unique([i for r in vis['rows']for v in r['muscles']if v['muscle']==p['k']for i in v['visibleBadFaceIDs']]).astype(int);return {'shapeBad':int(bad.sum()),'stockBad':int(((b0<.5)|(b0>2)).sum()),'newShapeBad':int(new.sum()),'worseRatios':int((worse>1e-5).sum()),'visibleBad':int(((a[vv]<.5)|(a[vv]>2)).sum()),'maxMoveMm':float(N(Y-p['Qmm']).max())}
rows=[]
for space,radius in [(2,5),(3,7),(4,10)]:
 uv=mid['uv'][ids];c=np.floor(uv/space).astype(int);_,inv=np.unique(c,axis=0,return_inverse=True);centers=[]
 for i in range(inv.max()+1):
  p=uv[inv==i];centers.append(p[np.argmin(N(p-p.mean(0)))])
 centers=np.array(centers);rad=np.minimum(radius,.9*tree.query(centers)[0]);good=rad>.25;centers=centers[good];rad=rad[good];K=len(rad)
 if K==0:continue
 def basis(uv):
  t=N(uv[:,None]-centers[None])/rad[None];z=np.clip(1-t,0,1);return z**4*(1+4*t)
 B=basis(mid['uv']);B0=B[ids];ww=np.sqrt(weights/max(weights.max(),1))
 # Encourage the 312 documented contour targets; no arbitrary bone coverage.
 for lam in (.3,1.,3.):
  mat=np.r_[B0*ww[:,None],np.eye(K)*lam];rhs=np.r_[ang[ids]*ww,np.zeros(K)]
  sol=lsq_linear(mat,rhs,bounds=(-.20,.20),tol=1e-8,lsmr_tol='auto')
  for blend in (.5,1):
   coef=sol.x*blend;tag=f'twist-{space:g}-{radius:g}-{lam:g}-{blend:g}';res=[]
   for p in parts:
    theta=basis(p['uv'])@coef;assert np.all(theta[p['pin']]==0)
    Y=pivot+p['z'][:,None]*axis+np.cos(theta[:,None])*p['r']+np.sin(theta[:,None])*np.cross(axis,p['r']);P=(Y*S).astype('<f4');P[p['pin']]=p['Q'][p['pin']];Y=P.astype(float)/S;assert np.array_equal(P[p['pin']],p['Q'][p['pin']]);P.tofile(O/f'{p["k"]}-{tag}-135.f32');r=metrics(p,Y);r.update(k=p['k'],sha=H(P.tobytes()),maxAngleRad=float(np.abs(theta).max()),ownerExact=True);res.append(r)
    if p['k']=='v60DeltMid':r['rightWeightedMoveMm']=float(np.sum(weights*((Y[ids]-p['Qmm'][ids])@right))/weights.sum())
   row={'tag':tag,'space':space,'radius':radius,'ridge':lam,'blend':blend,'centers':centers.tolist(),'radii':rad.tolist(),'coefs':coef.tolist(),'rows':res};rows.append(row);print(tag,K,[(z['k'],z['shapeBad'],z['visibleBad'],round(z['maxMoveMm'],3),round(z.get('rightWeightedMoveMm',0),3))for z in res],flush=True)
  (O/'humeral-twist0700.json').write_text(json.dumps({'scope':__doc__,'angle':a,'axis':axis.tolist(),'pivotMm':pivot.tolist(),'rows':rows,'releaseReady':False},indent=2))
