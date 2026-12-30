"""Feasibility of one common ambient map for upper + four shoulder muscles.
Factor into a trunk-to-clavicle base motion followed by scapula-relative
motion that leaves the original clavicle and trunk owners unchanged.
Exact source pins retained; separating slab feasibility only."""
from pathlib import Path
import numpy as np,json
from scipy.spatial import ConvexHull,cKDTree
from scipy.optimize import minimize
from scipy.spatial.transform import Rotation
D=Path('work0330');A=D/'payload';O=Path('work0400/results');R=Path('/tmp/stock-trap0330/reference');S=.00555;N=lambda a:np.linalg.norm(a,axis=-1);X=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);C=np.fromfile(A/'trap-owner.u8','u1');K=X[C==2];B=[X[C==1]];P=[]
for k in ('v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator'):
 v=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;w=np.fromfile(R/f'{k}-weights.bin','<f4');B.append(v[w==0]);P.extend(v[w==1])
B=np.concatenate(B);P=np.array(P);rig=json.load(open(A/'trap-compare-manifest.json'))['rig'];rows=[]
def rigid(b,V):return Rotation.from_quat(b['q']).apply(V-np.array(b['rest'])/S)+np.array(b['p'])/S
def gap(P,B,omega,d,c):
 t=np.linspace(0,1,129);pp=np.concatenate([Rotation.from_rotvec(s*omega).apply(P-c)+c+s*d for s in t]);margin=(N(omega)*N(P-c).max()+N(d))/256+1e-5;a=pp[ConvexHull(pp).vertices];b=B[ConvexHull(B).vertices];u=P.mean(0)-B.mean(0);u/=N(u)
 def f(v):v=v/N(v);return float((a@v).min()-(b@v).max()-margin)
 z=minimize(lambda v:-f(v),u,method='Powell',options={'maxiter':120});v=z.x/N(z.x);return {'axis':v.tolist(),'gapMm':f(v),'centerGapMm':f(u),'lipschitzReserveMm':margin,'fixedMax':float((B@v).max()),'pathMin':float((pp@v).min())}
for a in (30,60,90):
 b=rig[str(a)];rc=Rotation.from_quat(b['clavicle']['q']);rs=Rotation.from_quat(b['scapula']['q']);allp=np.concatenate([K,P]);c=K.mean(0);d=rigid(b['clavicle'],c[None])[0]-c;g0=gap(allp,B,rc.as_rotvec(),d,c)
 P1=rigid(b['clavicle'],P);P2=rigid(b['scapula'],P);K1=rigid(b['clavicle'],K);cc=P1.mean(0);dd=P2.mean(0)-cc;rr=rs*rc.inv();g1=gap(P1,np.r_[B,K1],rr.as_rotvec(),dd,cc)
 r={'angle':a,'base':g0,'relative':g1,'relativeRotationDeg':float(N(rr.as_rotvec())*180/np.pi),'relativePinDisplacementMm':[float(N(P1-P2).min()),float(N(P1-P2).max())],'sourceOwnerCounts':[len(B),len(K),len(P)],'finalMinScapClavPinDistanceMm':float(cKDTree(K1).query(P2)[0].min())};rows.append(r);print(r,flush=True)
(O/'multi-owner-gap0400.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
