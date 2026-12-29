"""Numerical space-time source-relative bone depth enclosure of all lat faces against one selected moving bone, for the exact candidate field and calibrated 88–90 p90 path.
Bound transformed point chord deviation by derivative norms, then use
triangle/time prism convex hull and signed-distance Lipschitz inequality.
Unresolved cells are NOT passes. Not formal directed-rounding, all bones,
full body, or physical-device validation."""
SCOPE=__doc__
from pathlib import Path
import json,numpy as np,sys
from scipy.spatial.transform import Rotation
r=Path(__file__).parent;old=r.parent/'recover0030';pr=r.parent/'recover1900';__file__=str(pr/'bone_screen1900.py');src=(pr/'bone_screen1900.py').read_text();exec(src[:src.index('q=[np.load(')].replace("else root/'bones'/row['file']","else pr/'bones'/row['file']"),globals());root=r
N=lambda x:np.linalg.norm(x,axis=-1);f32=lambda x:(x*S).astype('<f4').astype(float)/S
p=np.load(old/'start0030.npz');basis=np.load(old/'parametric-pose90-linear-basis0030.npz');W=basis['W'].copy();fi=basis['fixed'];support=json.load(open(r.parent/'recover2330/native-source-supports2330.json'));G={};xs=[];ys=[];ow=[];off=0
for k in [0,7,8,9]:
 q=np.load(r.parent/f'recover2030/lat90-sheet{k}-recovered2030.npz');X=q['X'];F=q['F'];G[k]=(off,len(X),F);xs.append(X);ys.append(p[f'positions{k}']);ow.extend(support['sheet'][str(k)]['owners']);off+=len(X)
X=np.concatenate(xs);Y=np.concatenate(ys);ow=np.array(ow)
def field(name,key):
 z=np.load(name);a=np.zeros_like(Y);a[z['index']]=z[key];return a
D=field(old/'continuous-velocity0030.npz','velocity');U=field(old/'reserve3-correction0030.npz','static');V=field(old/'reserve3-correction0030.npz','velocity');E2=field(old/'extension2-quadratic0030.npz','velocity');E3=field(old/'extension3-delta-quadratic0030.npz','velocity');V4=field(r/'reserve4-linear-delta0100.npz','velocity');Ex=E2+E3
rigs={x['elev']:x['bones']for x in json.load(open(r/'p88-90-native0100.json'))['rows']};angles=sorted([a for a in rigs if float((90-a)*32).is_integer()],reverse=True);assert len(angles)==65
B=np.zeros((len(fi),8))
for j,n in enumerate(('scapula','humerus')):
 b=rigs[90][n];c=np.asarray(b['rest'])/S;mask=ow==j+1;B[mask,4*j]=1;B[mask,4*j+1:4*j+4]=X[fi[mask]]-c
assert np.max(abs(W[fi]-B))<1e-7;W[fi]=B
d=json.load(open(old/'rig/bounds-input0030.json'));a=np.asarray(d['rows']);E=a[:,0];i=np.where(E==90)[0][0]-1;lo,hi=E[i:i+2];h=hi-lo;assert lo<=88<90==hi
p0,q,c,b=a[i-1,1:],a[i,1:],a[i+1,1:],a[i+2,1:];m=(c-p0)*h/(E[i+1]-E[i-1]);n=(b-q)*h/(E[i+2]-E[i]);u=3*(c-q)-2*m-n;v=2*(q-c)+m+n;t0=(88-lo)/h
d1=[];d2=[]
for M,U1,V1 in zip(m,u,v):
 t=[t0,1.]
 if abs(V1)>1e-30 and t0<=-U1/(3*V1)<=1:t.append(-U1/(3*V1))
 d1.append(max(abs((M+2*U1*x+3*V1*x*x)/h)for x in t));d2.append(max(abs((2*U1+6*V1*x)/h**2)for x in [t0,1.]))
d1=np.deg2rad(d1)*1.0001+1e-9;d2=np.deg2rad(d2)*1.0001+1e-9
Rc1=float(d1[:3].sum());Rs1=float(d1.sum());Rh1=np.pi/180*1.0001
Rc2=Rc1**2+float(d2[:3].sum());Rs2=Rs1**2+float(d2.sum());Rh2=float((np.pi/180)**2*1.0001+1e-9)
L=d['landmarksMm'];AC=N(np.array(L['AC'])-L['SC']);GH=N(np.array(L['GH'])-L['AC']);Ps1=AC*Rc1;Ph1=Ps1+GH*Rs1;Ps2=AC*Rc2;Ph2=Ps2+GH*Rs2
derivs={'clavicle':(Rc1,Rc2,0.,0.),'scapula':(Rs1,Rs2,Ps1,Ps2),'humerus':(Rh1,Rh2,Ph1,Ph2)}
# Exact source and candidate endpoints at 88 and 90, and full motion
# derivative bounds. First broad-phase the entire two-degree time span
# using a convex hull of endpoint faces, expanded by second-derivative
# chord bound, then evaluate only faces whose continuous swept hull can
# reach the selected bone's rest AABB.
boneName=sys.argv[1];blockStart=int(sys.argv[2]);blockEnd=int(sys.argv[3]);assert 0<=blockStart<blockEnd;row=next(x for x in rows if x['bone']==boneName);bone=Bone(row);assert bone.watertight
R1,R2,P1,P2=derivs[boneName]
WP1all=abs(W[:,0])*Ps1+N(W[:,1:4])*Rs1+abs(W[:,4])*Ph1+N(W[:,5:8])*Rh1+N(D+V+V4)+2*N(Ex)
WP2all=abs(W[:,0])*Ps2+N(W[:,1:4])*Rs2+abs(W[:,4])*Ph2+N(W[:,5:8])*Rh2+2*N(Ex)
endpoints={}
for a in [88,90]:
 z=np.concatenate([np.load(r/f'reserve4-{a}-endpoint0100.npz')[f'positions{k}'] for k in [0,7,8,9]])
 b=rigs[a][boneName];origin=np.array(b['p'])/S
 local=Rotation.from_quat(b['q']).inv().apply(z-origin)+np.array(b['rest'])/S
 endpoints[a]=(z,local,N(z-origin))
z0,T0,r0=endpoints[90];z1,T1,r1=endpoints[88]
rad=np.maximum(r0,r1)+(WP1all+P1)*2
Tc2=WP2all+P2+2*R1*(WP1all+P1)+R2*rad
mag=(np.maximum(abs(z0),abs(z1))+WP2all[:,None]*.5)*S;er=.5*np.spacing(np.nextafter(mag.astype('f4'),np.float32(np.inf))).astype(float)/S+1e-8;err=Tc2*.5+N(er)
chosen=[];faceids=[];sheet=[]
for k,(o,l,F) in G.items():
 FF=F+o;A=T0[FF];B=T1[FF];e=err[FF].max(1)
 lc=np.minimum(A.min(1),B.min(1))-e[:,None];hc=np.maximum(A.max(1),B.max(1))+e[:,None]
 f=np.flatnonzero(((lc<=bone.hi+1e-6)&(hc>=bone.lo-1e-6)).all(1));chosen.extend(FF[f]);faceids.extend(f);sheet.extend([k]*len(f))
print('broadphase',boneName,len(chosen),'of',sum(len(f)for o,l,f in G.values()),flush=True)
if not len(chosen):
 print('COMPLETE entire swept range outside rest AABB',flush=True);exit()
F=np.array(chosen);faceids=np.array(faceids);sheet=np.array(sheet);unique,ind=np.unique(F,return_inverse=True);F=ind.reshape(F.shape)
X0=f32(X[unique]);Y0=Y[unique];w=W[unique];D0=D[unique]+V[unique]+V4[unique];Ex0=Ex[unique]
WP1=abs(w[:,0])*Ps1+N(w[:,1:4])*Rs1+abs(w[:,4])*Ph1+N(w[:,5:8])*Rh1+N(D0)+2*N(Ex0)
WP2=abs(w[:,0])*Ps2+N(w[:,1:4])*Rs2+abs(w[:,4])*Ph2+N(w[:,5:8])*Rh2+2*N(Ex0)
poses=[]
for a in angles:
 C=np.zeros((8,3))
 for j,k in enumerate(('scapula','humerus')):
  b=rigs[a][k];b0=rigs[90][k];center=np.array(b0['rest'])/S;R=Rotation.from_quat(b['q']).as_matrix();R0=Rotation.from_quat(b0['q']).as_matrix();rest=np.array(b['rest'])/S;p1=np.array(b['p'])/S;p0=np.array(b0['p'])/S;C[4*j]=R@(center-rest)+p1-p0;C[4*j+1:4*j+4]=(R-R0).T
 z=Y0+w@C+(90-a)*D[unique]+U[unique]+(90-a)*V[unique]+max(0,89-a)**2*E2[unique]+max(0,89-a)**2*E3[unique]+(90-a)*V4[unique]
 # Exact rigid overwrite on source supports.
 for j,k in enumerate(('scapula','humerus')):
  mask=np.isin(unique,fi[ow==j+1]);b=rigs[a][k];z[mask]=Rotation.from_quat(b['q']).apply(X[unique[mask]]-np.array(b['rest'])/S)+np.array(b['p'])/S
 poses.append(z)
poses=np.array(poses)
for a in [88,89,90]:
 z=poses[angles.index(a)]
 endpoint=np.load(r/f'reserve4-{a}-endpoint0100.npz');end=np.concatenate([endpoint[f'positions{k}']for k in [0,7,8,9]])[unique]
 assert np.max(abs(z-end))<1e-8
print('swept candidate-face scope',len(unique),'vertices',len(F),'faces',dict((str(k),int((sheet==k).sum())) for k in [0,7,8,9]),'intervals',len(angles)-1,flush=True)
dt=1/32;h2=dt*dt/8
mag=(np.maximum(abs(poses[:-1]),abs(poses[1:]))+WP2[None,:,None]*h2)*S;rounding=.5*np.spacing(np.nextafter(mag.astype('f4'),np.float32(np.inf))).astype(float)/S+1e-8;rounding=N(rounding)
def sd(b,pts):
 if not len(pts):return np.empty(0)
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(pts));b.fn.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(pts),deep=False),u);return vtk_to_numpy(u).copy()
def split(T):
 a,b,c=T[:,0],T[:,1],T[:,2];d=(a+b)/2;e=(b+c)/2;f=(c+a)/2;return np.stack([np.stack([a,d,f],1),np.stack([d,b,e],1),np.stack([f,e,c],1),np.stack([d,e,f],1)],1).reshape(-1,3,3)
out=[];start=0;end=1
for row in [row]:
 bone=Bone(row);assert bone.watertight
 if bone.name in derivs:
  R1,R2,P1,P2=derivs[bone.name];T=[];rad=[]
  for i,a in enumerate(angles):
   b=rigs[a][bone.name];origin=np.array(b['p'])/S;T.append(Rotation.from_quat(b['q']).inv().apply(poses[i]-origin)+np.array(b['rest'])/S);rad.append(N(poses[i]-origin))
  T=np.array(T);rad=np.maximum(rad[:-1],rad[1:])+(WP1[None,:]+P1)*dt
  T2=WP2[None,:]+P2+2*R1*(WP1[None,:]+P1)+R2*rad
 else:T=poses;T2=WP2[None,:]
 err=T2*h2+rounding
 A=T[:-1][:,F];B=T[1:][:,F];ef=err[:,F].max(2)
 # Space-time hull outside expanded AABB cannot penetrate.
 lc=np.minimum(A.min(2),B.min(2))-ef[:,:,None];hc=np.maximum(A.max(2),B.max(2))+ef[:,:,None];hit=((lc<=bone.hi+1e-6)&(hc>=bone.lo-1e-6)).all(2)
 it,ff=np.where(hit);counts=len(it);S0=X0[F[ff]];A0=A[it,ff];B0=B[it,ff];ef=ef[it,ff]
 import hashlib
 H=lambda x:hashlib.sha256(np.ascontiguousarray(x).tobytes()).hexdigest()
 prismHash=H(np.c_[it,sheet[ff],faceids[ff]])
 k0=blockStart*2000;k1=min(blockEnd*2000,len(it));assert k0<k1
 C=0;upper=0.;bad=set();unknown=set();observed=0.
 # Preserve interval and face ID; bounded batches avoid memory explosion.
 for k in range(k0,k1,2000):
  ids=np.c_[it[k:min(k+2000,k1)],ff[k:min(k+2000,k1)]];t=S0[k:min(k+2000,k1)];a=A0[k:min(k+2000,k1)];b=B0[k:min(k+2000,k1)];e=ef[k:min(k+2000,k1)]
  for dep in range(15):
   if not len(t):break
   x=t.mean(1);y=(a.mean(1)+b.mean(1))*.5;rx=N(t-x[:,None]).max(1);ry=np.maximum(N(a-y[:,None]).max(1),N(b-y[:,None]).max(1))+e
   dy=sd(bone,y);C+=len(t);up=np.maximum(-dy+ry,0);keep=up>.09999
   if not keep.any():upper=max(upper,float(up.max(initial=0)));break
   x=x[keep];y=y[keep];rx=rx[keep];ry=ry[keep];dy=dy[keep];ids=ids[keep];t=t[keep];a=a[keep];b=b[keep];e=e[keep]
   dx=sd(bone,x);up=np.maximum(-dy+ry,0)-np.maximum(-dx-rx,0)
   lo=np.maximum(-dy-e,0)-np.maximum(-dx,0);good=up<=.09999;fail=lo>.10001
   upper=max(upper,float(up[good].max(initial=0)));observed=max(observed,float(lo.max(initial=0)));bad.update(tuple(v)for v in ids[fail]);remain=~(good|fail)
   if not remain.any():break
   if dep==14 or len(t[remain])*4>300000:
    unknown.update(tuple(v)for v in ids[remain]);break
   t=split(t[remain]);a=split(a[remain]);b=split(b[remain]);e=np.repeat(e[remain],4);ids=np.repeat(ids[remain],4,axis=0)
   if (k-k0)//2000%5==0:print('PARTITION PROGRESS',boneName,k,min(k+2000,k1),k1,'cells',C,'bad',len(bad),'unknown',len(unknown),flush=True)
 fmt=lambda S:[{'fromAngle':angles[i],'toAngle':angles[i+1],'sheet':int(sheet[j]),'face':int(faceids[j])}for i,j in sorted(S)]
 z=dict(bone=bone.name,prisms=k1-k0,totalPrisms=counts,partitionStart=k0,partitionEnd=k1,prismHash=prismHash,cellsTested=C,maxCertifiedUpperMm=upper,maxObservedLowerMm=observed,violating=len(bad),unresolved=len(unknown-bad),violations=fmt(bad),unresolvedIDs=fmt(unknown-bad));out.append(z);print(z if (z['violating']or z['unresolved'])else {k:v for k,v in z.items() if not k.endswith('IDs') and k!='violations'},flush=True)
 (r/f'continuous-bone-full-{boneName}-partition-{blockStart}-{blockEnd}-0100.json').write_text(json.dumps(dict(scope=SCOPE,faces=len(F),allFaces=sum(len(f)for o,l,f in G.values()),intervals=64,rows=out,fullCoverage=(k0==0 and k1==counts),releaseReady=False),indent=2))
print('PARTITION COMPLETE',len(out),'bad',sum(x['violating']for x in out),'unknown',sum(x['unresolved']for x in out),flush=True)
