"""High-elevation upper trapezius, common material chart with exact
owner-cell rigid anchors and conservative full ambient singular,
all-plane area, volume and global strong-monotonicity constraints.
Fit historical rejected flow only as a soft shape reference; all source
owner identities same, and bone/other muscle/display still independent.
Numerical optimizer, not actual motion or release proof."""
import importlib.util,numpy as np,json,time,sys
from pathlib import Path
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
t=load('tr','research/20261231-1400/trap-grid-screen1400.py');a=load('area','research/20261231-1000/component-grid-area1000.py');g=t.g;X=t.X;F=t.F;C=t.C;S=t.S;D=t.D;target=t.Y;H=t.H
h=float(sys.argv[1]);phase=tuple(map(int,sys.argv[2]));weight=float(sys.argv[3]);iters=int(sys.argv[4]);name=f'trap-ambient-h{h:g}-p{"".join(map(str,phase))}-w{weight:g}';ts=time.time()
lo,n,node,j,w,pa,pb,over=t.grid(h,phase);assert not len(over);N=len(node);fixed=np.sort(np.r_[pa,pb]);free=np.setdiff1d(np.arange(N),fixed);F0=node.copy();F0[pb]=t.transform(node[pb]);T=Rotation.from_rotvec(t.rot.as_rotvec()*.5).as_matrix()
ia,ib=g.tetra_edges(n);K=g.graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();M=len(ia);mu=1e-5
# Equal raw source area contribution approximates mesh-density independent
# surface fitting, normalized to mean one per raw source point.
area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass=np.maximum(mass,np.median(mass[mass>0])*.05);mass=mass/mass.mean()
W=coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(X),N)).tocsr();W0=diags(mass);L=W.T@W0@W;rhsFit=W.T@(mass[:,None]*target)
# Smooth initial guess least squares of displacement; no bone constraints
# from rejected prior flow, independent geometry checked later.
A=2*K+weight*L+diags(np.full(N,mu));fac=splu(A[free][:,free].tocsc());cross=A[free][:,fixed]@F0[fixed]
def solve(rhs):
 Y=F0.copy();Y[free]=fac.solve(rhs[free]-cross);return Y
Y=solve(2*K@node+weight*rhsFit+mu*node)
def matmet(Y):
 J=g.J(Y,ia,ib,h);q=a.met(J);B=T.T@J;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0]
 s=np.linalg.svd(J,compute_uv=False);det=np.linalg.det(J);bad=np.maximum(.5-s[:,2],0)**2+np.maximum(s[:,0]-2,0)**2+np.maximum(.5-det,0)**2+np.maximum(det-2,0)**2+np.maximum(.5-s[:,1]*s[:,2],0)**2+np.maximum(s[:,0]*s[:,1]-2,0)**2
 pos=W@Y;res=pos-target;fit=float(np.sqrt(np.sum(mass[:,None]*res*res)/mass.sum()))
 return {**q,'monoMin':float(v.min()),'monoBad':int((v<.012).sum()),'materialSeverity':float(bad.sum()),'monoSeverity':float(np.sum(np.maximum(.012-v,0)**2)),'fitRMSmm':fit}
def key(q):return (q['badTets']+q['monoBad']>0,q['materialSeverity']+q['monoSeverity'],q['fitRMSmm'])
def valid(q):return not(q['badTets']or q['monoBad'])
def mono(J):
 B=T.T@J;A=(B+B.transpose(0,2,1))*.5;v,U=np.linalg.eigh(A);return T@(B-A+(U*np.maximum(v,.035)[:,None,:])@U.transpose(0,2,1))
def scatter(Q):
 R=Q.transpose(0,2,1).reshape(-1,3)*h
 return np.stack([np.bincount(bb,weights=R[:,k],minlength=N)-np.bincount(aa,weights=R[:,k],minlength=N)for k in range(3)],1)
base=matmet(Y);best=Y.copy();bestq=base;hist=[{'iteration':0,**base}];print(name,'init',base,flush=True)
U=np.zeros((M,3,3));V=np.zeros_like(U)
if not valid(base):
 for it in range(1,iters+1):
  J=g.J(Y,ia,ib,h);C1=mono(J+U);C2=a.proj(J+V)
  Y=solve(scatter(C1-U)+scatter(C2-V)+weight*rhsFit+mu*node);J=g.J(Y,ia,ib,h);U+=J-C1;V+=J-C2
  if it%10==0 or it==iters:
   q=matmet(Y);hist.append({'iteration':it,**q})
   if key(q)<key(bestq):bestq=q;best=Y.copy()
   if it%30==0 or valid(q):print(name,it,q['badTets'],q['monoBad'],q['fitRMSmm'],q['materialSeverity'],'sec',round(time.time()-ts),flush=True)
   if valid(q):break
  if time.time()-ts>330:break
Y=best;assert np.array_equal(Y[fixed],F0[fixed]);pos=(W@Y*S).astype('<f4');want=t.target if hasattr(t,'target')else np.fromfile(D/'trap-extra/ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3);pinExact=np.array_equal(pos[C!=0],want[C!=0]);V0=pos.astype(float)/S;A0=X[F];B0=V0[F];norm=lambda x:np.linalg.norm(x,axis=-1);e=norm(B0-B0[:,[1,2,0]])/norm(A0-A0[:,[1,2,0]]);a0=norm(np.cross(A0[:,1]-A0[:,0],A0[:,2]-A0[:,0]));a1=norm(np.cross(B0[:,1]-B0[:,0],B0[:,2]-B0[:,0]));r=a1/a0
q={'scope':__doc__,'angle':135,'h':h,'phase':phase,'weight':weight,'sourceSHA':t.r['sourceRestSHA'],'facesSHA':t.r['facesSHA'],'ownerSHA':t.r['classesSHA'],'targetSHA':H(want.tobytes()),'nodes':N,'ambientTets':M,'pinNodesTrunk':len(pa),'pinNodesClavicle':len(pb),'initial':base,'final':bestq,'history':hist,'pinFloat32Exact':bool(pinExact),'rawChordEdgeFail':int(((e<.5)|(e>2)).sum()),'rawChordAreaFail':int(((r<.5)|(r>2)).sum()),'shapeRange':[float(e.min()),float(e.max()),float(r.min()),float(r.max())],'maxRawVertexDifferenceFromTargetMm':float(np.linalg.norm(V0-target,axis=1).max()),'seconds':time.time()-ts,'releaseReady':False}
if valid(bestq)and pinExact:
 f=D/(name+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=Y,referenceRotation=T,position=pos,pinTrunk=pa,pinClavicle=pb);q.update({'fileSHA':H(f.read_bytes()),'fieldSHA':H(Y.tobytes()),'positionSHA':H(pos.tobytes())})
(D/(name+'.json')).write_text(json.dumps(q,indent=2));print(name,'DONE',q['final'],'pins',pinExact,'chord',q['rawChordEdgeFail'],q['rawChordAreaFail'],flush=True)
