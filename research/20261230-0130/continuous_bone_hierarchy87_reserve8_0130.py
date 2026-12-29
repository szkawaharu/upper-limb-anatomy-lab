"""Numerical adaptive space-time source-relative bone depth enclosure of all 4 native lat charts against one selected moving bone, for the exact candidate field and calibrated 87–88 p90 path.
Bound transformed point chord deviation by derivative norms, then use
triangle/time prism convex hull and signed-distance Lipschitz inequality.
Unresolved cells are NOT passes. Not formal directed-rounding, all bones,
full body, or physical-device validation."""
SCOPE=__doc__
from pathlib import Path
import json,numpy as np,sys
from scipy.spatial.transform import Rotation
r=Path(__file__).parent;recprev=r.parent/'recover0100';old=r.parent/'recover0030';pr=r.parent/'recover1900';__file__=str(pr/'bone_screen1900.py');src=(pr/'bone_screen1900.py').read_text();exec(src[:src.index('q=[np.load(')].replace("else root/'bones'/row['file']","else pr/'bones'/row['file']"),globals());root=r
N=lambda x:np.linalg.norm(x,axis=-1);f32=lambda x:(x*S).astype('<f4').astype(float)/S
p=np.load(old/'start0030.npz');basis=np.load(old/'parametric-pose90-linear-basis0030.npz');W=basis['W'].copy();fi=basis['fixed'];support=json.load(open(r.parent/'recover2330/native-source-supports2330.json'));G={};xs=[];ys=[];ow=[];off=0
for k in [0,7,8,9]:
 q=np.load(r.parent/f'recover2030/lat90-sheet{k}-recovered2030.npz');X=q['X'];F=q['F'];G[k]=(off,len(X),F);xs.append(X);ys.append(p[f'positions{k}']);ow.extend(support['sheet'][str(k)]['owners']);off+=len(X)
X=np.concatenate(xs);Y=np.concatenate(ys);ow=np.array(ow)
def field(name,key):
 z=np.load(name);a=np.zeros_like(Y);a[z['index']]=z[key];return a
D=field(old/'continuous-velocity0030.npz','velocity');U=field(old/'reserve3-correction0030.npz','static');V=field(old/'reserve3-correction0030.npz','velocity');E2=field(old/'extension2-quadratic0030.npz','velocity');E3=field(old/'extension3-delta-quadratic0030.npz','velocity');V4=field(recprev/'reserve4-linear-delta0100.npz','velocity');Ex=E2+E3
bulk=np.zeros_like(Y);o,l,_=G[7];bulk[o:o+l]=np.load(recprev/'sheet7-volume-seed87_0100.npz')['velocity'];V5=field(recprev/'extension87-local-ramp0100.npz','velocity');V6=field(r/'reserve5-ramp-delta0130.npz','velocity');V7=field(r/'reserve6-local-delta0130.npz','velocity');V8=field(r/'reserve8-bone-ramp-delta0130.npz','velocity');bulkSum=bulk+V5+V6+V8;localSum=V7
def ramp(a):
 t=max(0,88-a);return t*t/.125 if t<=.0625 else t-.03125
def localRamp(a):return max(0,87.5-a)**2*4
rigs={x['elev']:x['bones']for x in json.load(open(r/'p87-90-native0130.json'))['rows']};angles=sorted([a for a in rigs if 87<=a<=88],reverse=True);assert len(angles)==129
B=np.zeros((len(fi),8))
for j,n in enumerate(('scapula','humerus')):
 b=rigs[90][n];c=np.asarray(b['rest'])/S;mask=ow==j+1;B[mask,4*j]=1;B[mask,4*j+1:4*j+4]=X[fi[mask]]-c
assert np.max(abs(W[fi]-B))<1e-7;W[fi]=B
d=json.load(open(old/'rig/bounds-input0030.json'));a=np.asarray(d['rows']);E=a[:,0];i=np.where(E==90)[0][0]-1;lo,hi=E[i:i+2];h=hi-lo;assert lo<=87<90==hi
p0,q,c,b=a[i-1,1:],a[i,1:],a[i+1,1:],a[i+2,1:];m=(c-p0)*h/(E[i+1]-E[i-1]);n=(b-q)*h/(E[i+2]-E[i]);u=3*(c-q)-2*m-n;v=2*(q-c)+m+n;t0=(87-lo)/h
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
boneName=sys.argv[1];start=int(sys.argv[2]);limit=int(sys.argv[3]);row=next(x for x in rows if x['bone']==boneName);bone=Bone(row);assert bone.watertight
R1,R2,P1,P2=derivs[boneName]
WP1all=abs(W[:,0])*Ps1+N(W[:,1:4])*Rs1+abs(W[:,4])*Ph1+N(W[:,5:8])*Rh1+N(D+V+V4)+4*N(Ex)+N(bulkSum)+4*N(localSum)
WP2all=abs(W[:,0])*Ps2+N(W[:,1:4])*Rs2+abs(W[:,4])*Ph2+N(W[:,5:8])*Rh2+2*N(Ex)+16*N(bulkSum)+8*N(localSum)
endpoints={}
for a in [87,88]:
 ep=np.load(recprev/'reserve4-88-endpoint0100.npz' if a==88 else r/'reserve8-87-endpoint0130.npz');z=np.concatenate([ep[f'positions{k}'] for k in [0,7,8,9]])
 b=rigs[a][boneName];origin=np.array(b['p'])/S
 local=Rotation.from_quat(b['q']).inv().apply(z-origin)+np.array(b['rest'])/S
 endpoints[a]=(z,local,N(z-origin))
z0,T0,r0=endpoints[88];z1,T1,r1=endpoints[87]
rad=np.maximum(r0,r1)+(WP1all+P1)*1
Tc2=WP2all+P2+2*R1*(WP1all+P1)+R2*rad
mag=(np.maximum(abs(z0),abs(z1))+WP2all[:,None]/8)*S;er=.5*np.spacing(np.nextafter(mag.astype('f4'),np.float32(np.inf))).astype(float)/S+1e-8;err=Tc2/8+N(er)
chosen=[];faceids=[];sheet=[]
for k,(o,l,F) in G.items():
 FF=F+o;A=T0[FF];B=T1[FF];e=err[FF].max(1)
 lc=np.minimum(A.min(1),B.min(1))-e[:,None];hc=np.maximum(A.max(1),B.max(1))+e[:,None]
 f=np.flatnonzero(((lc<=bone.hi+1e-6)&(hc>=bone.lo-1e-6)).all(1));chosen.extend(FF[f]);faceids.extend(f);sheet.extend([k]*len(f))
print('broadphase',boneName,len(chosen),'of',sum(len(f)for o,l,f in G.values()),flush=True)
if not len(chosen):
 print('COMPLETE entire swept range outside rest AABB',flush=True);exit()
F=np.array(chosen);faceids=np.array(faceids);sheet=np.array(sheet)
prior=np.load(r/'reserve7b-bone-local-delta0130.npz');changed=(N(V8)>0);changed[prior['index']]=True
target=(changed[F].any(1))|((sheet==0)&np.isin(faceids,[611,624,630,634]))
allCandidate=len(F);F=F[target];faceids=faceids[target];sheet=sheet[target];print('target changed prisms faces',len(F),'of',allCandidate,flush=True)
unique,ind=np.unique(F,return_inverse=True);F=ind.reshape(F.shape)
X0=f32(X[unique]);Y0=Y[unique];w=W[unique];D0=D[unique]+V[unique]+V4[unique];Ex0=Ex[unique]
WP1=WP1all[unique]
WP2=WP2all[unique];bulk2=16*N(bulkSum[unique]);local2=8*N(localSum[unique])
poses=[]
for a in angles:
 C=np.zeros((8,3))
 for j,k in enumerate(('scapula','humerus')):
  b=rigs[a][k];b0=rigs[90][k];center=np.array(b0['rest'])/S;R=Rotation.from_quat(b['q']).as_matrix();R0=Rotation.from_quat(b0['q']).as_matrix();rest=np.array(b['rest'])/S;p1=np.array(b['p'])/S;p0=np.array(b0['p'])/S;C[4*j]=R@(center-rest)+p1-p0;C[4*j+1:4*j+4]=(R-R0).T
 z=Y0+w@C+(90-a)*D[unique]+U[unique]+(90-a)*V[unique]+max(0,89-a)**2*E2[unique]+max(0,89-a)**2*E3[unique]+(90-a)*V4[unique]+ramp(a)*bulk[unique]+ramp(a)*V5[unique]+ramp(a)*V6[unique]+localRamp(a)*V7[unique]+ramp(a)*V8[unique]
 # Exact rigid overwrite on source supports.
 for j,k in enumerate(('scapula','humerus')):
  mask=np.isin(unique,fi[ow==j+1]);b=rigs[a][k];z[mask]=Rotation.from_quat(b['q']).apply(X[unique[mask]]-np.array(b['rest'])/S)+np.array(b['p'])/S
 poses.append(z)
poses=np.array(poses)
for a in [87,88]:
 z=poses[angles.index(a)]
 endpoint=np.load(recprev/'reserve4-88-endpoint0100.npz' if a==88 else r/'reserve8-87-endpoint0130.npz');end=np.concatenate([endpoint[f'positions{k}']for k in [0,7,8,9]])[unique]
 assert np.max(abs(z-end))<1e-8
print('swept candidate-face scope',len(unique),'vertices',len(F),'faces',dict((str(k),int((sheet==k).sum())) for k in [0,7,8,9]),'intervals',len(angles)-1,flush=True)
def sd(b,pts):
 if not len(pts):return np.empty(0)
 u=vtk.vtkDoubleArray();u.SetNumberOfComponents(1);u.SetNumberOfTuples(len(pts));b.fn.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(pts),deep=False),u);return vtk_to_numpy(u).copy()
def split(T):
 a,b,c=T[:,0],T[:,1],T[:,2];d=(a+b)/2;e=(b+c)/2;f=(c+a)/2;return np.stack([np.stack([a,d,f],1),np.stack([d,b,e],1),np.stack([f,e,c],1),np.stack([d,e,f],1)],1).reshape(-1,3,3)

# Transform all exact candidate knots into this bone's rest coordinates.
T=[];rad=[]
for i,a in enumerate(angles):
 b=rigs[a][boneName];origin=np.array(b['p'])/S;T.append(Rotation.from_quat(b['q']).inv().apply(poses[i]-origin)+np.array(b['rest'])/S);rad.append(N(poses[i]-origin))
T=np.array(T);rad=np.array(rad)
# Global componentwise roundoff bound and local per-cell chord error; the
# inverse-rotation norm and translation derivative bounds also cover C1 join.
mag=(np.maximum(abs(poses[0]),abs(poses[-1]))+WP2[:,None]/8)*S
rounding=N(.5*np.spacing(np.nextafter(mag.astype('f4'),np.float32(np.inf))).astype(float)/S+1e-8)
import hashlib,time
H=lambda a:hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
faceHash=H(np.c_[sheet,faceids]);end=min(start+limit,len(F));assert start<end
SCOPE2='Adaptive binary time / dyadic barycentric space hierarchy; four native lat charts only, source-relative signed depth, numerical enclosure with conservative derivative and distance bounds. Candidate faces outside swept AABB excluded; no formal interval arithmetic or whole-body claim.'
outpath=r/f'hier87-reserve8-local-{boneName}-{start}-{end}-0130.json';summary=dict(scope=SCOPE2+' Local changed/witness faces only; previous full proof not inherited.',bone=boneName,allFaces=sum(len(f)for o,l,f in G.values()),broadphaseFaces=len(F),candidateFaceHash=faceHash,range=[start,end],blocks=[],complete=False,releaseReady=False)
def store():
 outpath.write_text(json.dumps(summary,indent=2))
for begin in range(start,end,32):
 finish=min(begin+32,end);face=np.arange(begin,finish);lo=np.zeros(len(face),int);hi=np.full(len(face),128,int);bary=np.broadcast_to(np.eye(3),(len(face),3,3)).copy();depth=np.zeros(len(face),int)
 bad=set();unknown=set();C=0;maximum=0.;lower=0.;tstart=time.monotonic();k=0
 while len(face):
  if C+len(face)>500000 or time.monotonic()-tstart>90:
   unknown.update((int(j),int(a),int(b))for j,a,b in zip(face,lo,hi));break
  F0=F[face];h=(hi-lo)/128.;d=rad[lo[:,None],F0];e=rad[hi[:,None],F0];Rmax=np.maximum(d,e)+(WP1[F0]+P1)*h[:,None]
  # g'' active only in first 1/16 degree; local'' active only below87.5.
  w2=WP2[F0]-bulk2[F0]*(lo[:,None]>=8)-local2[F0]*(hi[:,None]<=64)
  sec=w2+P2+2*R1*(WP1[F0]+P1)+R2*Rmax
  # Error at each original triangle vertex, propagate through nonnegative barycentric weights.
  er=sec*h[:,None]**2/8+rounding[F0]
  er=np.einsum('nvi,ni->nv',bary,er).max(1)
  A=np.einsum('nvi,nij->nvj',bary,T[lo[:,None],F0]);B=np.einsum('nvi,nij->nvj',bary,T[hi[:,None],F0]);Xb=np.einsum('nvi,nij->nvj',bary,X0[F0])
  lc=np.minimum(A.min(1),B.min(1))-er[:,None];hc=np.maximum(A.max(1),B.max(1))+er[:,None]
  paired=np.maximum(N(A-Xb),N(B-Xb)).max(1)+er;keep=((lc<=bone.hi+1e-6)&(hc>=bone.lo-1e-6)).all(1)&(paired>.09999)
  C+=len(face)
  if not keep.any():break
  face,lo,hi,bary,depth,A,B,Xb,er=(v[keep] for v in (face,lo,hi,bary,depth,A,B,Xb,er))
  x=Xb.mean(1);y=(A.mean(1)+B.mean(1))*.5;rx=N(Xb-x[:,None]).max(1);ry=np.maximum(N(A-y[:,None]).max(1),N(B-y[:,None]).max(1))+er
  dy=sd(bone,y);simple=np.maximum(-dy+ry,0);q=simple>.09999;maximum=max(maximum,float(simple[~q].max(initial=0)))
  if not q.any():break
  face,lo,hi,bary,depth,A,B,Xb,er,x,y,rx,ry,dy=(v[q] for v in (face,lo,hi,bary,depth,A,B,Xb,er,x,y,rx,ry,dy))
  dx=sd(bone,x);up=np.maximum(-dy+ry,0)-np.maximum(-dx-rx,0);low=np.maximum(-dy-er,0)-np.maximum(-dx,0)
  good=up<=.09999;fail=low>.10001;maximum=max(maximum,float(up[good].max(initial=0)));lower=max(lower,float(low.max(initial=0)))
  bad.update((int(j),int(a),int(b))for j,a,b in zip(face[fail],lo[fail],hi[fail]))
  q=~(good|fail)
  if not q.any():break
  face,lo,hi,bary,depth,A,B,er=(v[q] for v in (face,lo,hi,bary,depth,A,B,er))
  temporal=.5*N(A-B).max(1)+er;mid=(A+B)*.5;spatial=N(mid-mid.mean(1)[:,None]).max(1)
  # Time splitting is preferred once its uncertainty competes with spatial extent.
  timecut=(hi-lo>1)&((hi-lo>4)|(temporal>.35*spatial)|(depth>=12));spacecut=(~timecut)&(depth<14)
  q=~(timecut|spacecut);unknown.update((int(j),int(a),int(b))for j,a,b in zip(face[q],lo[q],hi[q]))
  # Children partition the entire time/space cell exactly, and never overlap interiors.
  for_time=(face[timecut],lo[timecut],hi[timecut],bary[timecut],depth[timecut]);m=(for_time[1]+for_time[2])//2
  j1=np.r_[for_time[0],for_time[0]];l1=np.r_[for_time[1],m];h1=np.r_[m,for_time[2]];b1=np.concatenate([for_time[3],for_time[3]]);d1=np.r_[for_time[4],for_time[4]]
  face=np.r_[j1,np.repeat(face[spacecut],4)];lo=np.r_[l1,np.repeat(lo[spacecut],4)];hi=np.r_[h1,np.repeat(hi[spacecut],4)];bary=np.concatenate([b1,split(bary[spacecut])]);depth=np.r_[d1,np.repeat(depth[spacecut]+1,4)];k+=1
  if k>30:
   unknown.update((int(j),int(a),int(b))for j,a,b in zip(face,lo,hi));break
 # A face is qualified only if the entire partition had no undecidable or
 # violating cell. Store exact original face/time IDs and range coverage.
 fmt=lambda q:[dict(sheet=int(sheet[j]),face=int(faceids[j]),fromAngle=angles[a],toAngle=angles[b])for j,a,b in sorted(q)]
 zz=dict(range=[begin,finish],cells=C,violating=len(bad),unresolved=len(unknown-bad),badFaces=len({x[0]for x in bad}),unresolvedFaces=len({x[0]for x in unknown-bad}),maxCertifiedUpperMm=maximum,maxObservedLowerMm=lower,violations=fmt(bad),uncertainties=fmt(unknown-bad),seconds=round(time.monotonic()-tstart,2))
 summary['blocks'].append(zz);store();print({k:v for k,v in zz.items()if k not in ('violations','uncertainties')},flush=True)
summary['complete']=True;summary['coversEntireBone']=start==0 and end==len(F);store();print('PARTITION DONE',boneName,start,end,sum(x['badFaces']for x in summary['blocks']),sum(x['unresolvedFaces']for x in summary['blocks']),flush=True)
