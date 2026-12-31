"""Exact-raw lower trapezius diagnostic ambient chart. Preserve inherited
raw and original coarse trunk pins; current model has no exact scapular
owner, do not invent one. Fit stock fan prolongation only as soft target.
P1 material/area/volume/monotonicity constraints unchanged. Exact
partition, parent contact, bone and visibility independently required."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,itertools
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
from fractions import Fraction as Q
S=.00555;G=Path('../grid0200');P=G/'lower-raw';D=Path('../grid1400');R=G/'lower-raw-rig';k='v59TrapLower';H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
h=float(sys.argv[1]);phase=np.array(list(map(int,sys.argv[2])));weight=float(sys.argv[3]);iters=int(sys.argv[4]);angle=float(sys.argv[5])if len(sys.argv)>5 else 135.;mode=sys.argv[6]if len(sys.argv)>6 else 'smooth'
name=f'lower-ambient-a{angle:g}-h{h:g}-p{"".join(map(str,phase))}-w{weight:g}-{mode}0200'
raw=np.fromfile(P/(k+'-rawAtlas.bin'),'<f8').reshape(-1,3);F=np.fromfile(P/(k+'-faces.bin'),'<u4').reshape(-1,3);parent=np.fromfile(P/(k+'-parent.bin'),'<u4')
# Exact rational atlas→canonical mm (higher precision than derived world).
s=Q(111,20000)
def canonical(v):
 a,b,c=map(lambda x:Q(float(x)),v);return (-(a+14),Q(17,10)/s+c-1341,b+72+Q(2,25)/s)
X=np.array([[float(x)for x in canonical(v)]for v in raw],'<f8');sr=json.load(open(R/'receipt.json'));r=next(p for p in sr['rawReplay']['rows']if p['angle']==angle);t=next(x for x in r['modes']if x['mode']==mode);b=(R/t['positions']['name']).read_bytes();assert H(b)==t['positions']['sha'];Yt=np.frombuffer(b,'<f8').reshape(-1,3)/S
w0=np.fromfile(R/'reference'/f'{k}-weights.bin','<f4');pc=np.fromfile(R/'reference'/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;pin=np.flatnonzero(w0[parent]==0);vp=pc[w0==0];assert (w0==1).sum()==0 and len(pin)==2055;assert np.max(abs(Yt[pin]-X[pin]))<1e-10
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=')])
# Use raw source bounds to exactly match source partition grid; virtual pins
# lie within it. The stock near-insertion behavior is fitted softly only.
ph=phase*h/2;lo=np.floor((X.min(0)-ph)/h)*h+ph-h;hi=np.ceil((X.max(0)-ph)/h)*h+ph+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node)
j,w=weights(X,lo,n,h);jj,ww=weights(vp,lo,n,h);fixed=np.unique(np.r_[j[pin][w[pin]>0],jj[ww>0]]);free=np.setdiff1d(np.arange(N),fixed)
ia,ib=tetra_edges(n);K=graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();M=len(ia);mu=1e-5
rig=next(x['meta']['bones']for x in sr['poses']if x['angle']==angle)['scapula'];T=Rotation.from_rotvec(Rotation.from_quat(rig['q']).as_rotvec()*.5).as_matrix()
area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass=np.maximum(mass,np.median(mass[mass>0])*.05);mass=mass/mass.mean()
W=coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(X),N)).tocsr();W0=diags(mass);L=W.T@W0@W;rhsFit=W.T@(mass[:,None]*Yt)
A=2*K+weight*L+diags(np.full(N,mu));fac=splu(A[free][:,free].tocsc());cross=A[free][:,fixed]@node[fixed]
def solve(rhs):
 Y=node.copy();Y[free]=fac.solve(rhs[free]-cross);return Y
Y=solve(2*K@node+weight*rhsFit+mu*node)
def assess(Y):
 A=J(Y,ia,ib,h);q=met(A);B=T.T@A;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];sv=np.linalg.svd(A,compute_uv=False);dt=np.linalg.det(A)
 bad=np.maximum(.5-sv[:,2],0)**2+np.maximum(sv[:,0]-2,0)**2+np.maximum(.5-dt,0)**2+np.maximum(dt-2,0)**2+np.maximum(.5-sv[:,1]*sv[:,2],0)**2+np.maximum(sv[:,0]*sv[:,1]-2,0)**2
 pos=W@Y;res=pos-Yt;fit=float(np.sqrt(np.sum(mass[:,None]*res*res)/mass.sum()));q.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()),materialSeverity=float(bad.sum()),monoSeverity=float(np.sum(np.maximum(.012-v,0)**2)),fitRMSMm=fit);return q
def key(q):return (q['badTets']+q['monoBad']>0,q['materialSeverity']+q['monoSeverity'],q['fitRMSMm'])
def valid(q):return not(q['badTets']or q['monoBad'])
def mono(A):
 B=T.T@A;S0=(B+B.transpose(0,2,1))*.5;v,U=np.linalg.eigh(S0);return T@(B-S0+(U*np.maximum(v,.035)[:,None,:])@U.transpose(0,2,1))
def scatter(Q):
 R=Q.transpose(0,2,1).reshape(-1,3)*h;return np.stack([np.bincount(bb,weights=R[:,k],minlength=N)-np.bincount(aa,weights=R[:,k],minlength=N)for k in range(3)],1)
init=assess(Y);best=Y.copy();bestq=init;hist=[dict(iteration=0,**init)];print(name,'init',init,flush=True);U=np.zeros((M,3,3));V=np.zeros_like(U)
if not valid(init):
 for it in range(1,iters+1):
  A=J(Y,ia,ib,h);C1=mono(A+U);C2=proj(A+V);Y=solve(scatter(C1-U)+scatter(C2-V)+weight*rhsFit+mu*node);A=J(Y,ia,ib,h);U+=A-C1;V+=A-C2
  if it%10==0 or it==iters:
   q=assess(Y);hist.append(dict(iteration=it,**q))
   if key(q)<key(bestq):bestq=q;best=Y.copy()
   if it%30==0 or valid(q):print(name,it,q['badTets'],q['monoBad'],q['fitRMSMm'],q['materialSeverity'],round(time.time()-ts),flush=True)
   if valid(q):break
  if time.time()-ts>270:break
Y=best;assert np.array_equal(Y[fixed],node[fixed]);mapped=W@Y;rawWant=(X[pin]*S).astype('<f4');rawExact=np.array_equal((mapped[pin]*S).astype('<f4'),rawWant);vMapped=np.einsum('ij,ijk->ik',ww,Y[jj]);virtualExact=np.array_equal((vMapped*S).astype('<f4'),(vp*S).astype('<f4'));assert rawExact and virtualExact
# Chord check is only diagnostic until exact source-clipped partition.
A=X[F];B=mapped[F];norm=lambda v:np.linalg.norm(v,axis=-1);er=norm(B-B[:,[1,2,0]])/norm(A-A[:,[1,2,0]]);ar=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]))/norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]))
r=dict(scope=__doc__,tag=name,angle=angle,step=h,phase=phase.tolist(),weight=weight,targetMode=mode,rawSourceVertices=len(X),rawSourceFaces=len(F),rawAtlasSHA=H(raw.tobytes()),rawFacesSHA=H(F.tobytes()),rawTrunkPins=len(pin),virtualTrunkPins=len(vp),clavicleOrScapulaExactPins=0,lockedSupportNodes=len(fixed),nodes=N,tets=M,init=init,final=bestq,history=hist,rawOwnerFloat32Exact=rawExact,virtualOwnerFloat32Exact=virtualExact,rawChordEdgeViolations=int(((er<.5)|(er>2)).sum()),rawChordAreaViolations=int(((ar<.5)|(ar>2)).sum()),rawTargetMaxDifferenceMm=float(np.linalg.norm(mapped-Yt,axis=1).max()),maxDisplacementMm=float(np.linalg.norm(mapped-X,axis=1).max()),seconds=time.time()-ts,releaseReady=False)
if valid(bestq):
 f=D/(name+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=Y,referenceRotation=T,pinTrunk=fixed,sourcePosition=(mapped*S).astype('<f4'));r.update(fieldSHA=H(Y.tobytes()),fileSHA=H(f.read_bytes()))
(G/(name+'.json')).write_text(json.dumps(r,indent=2));print(name,'DONE',r['final'],'owner',rawExact,virtualExact,'chord',r['rawChordEdgeViolations'],r['rawChordAreaViolations'],flush=True)
