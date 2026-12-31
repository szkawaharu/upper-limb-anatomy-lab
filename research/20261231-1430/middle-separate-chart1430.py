"""Separate source-conforming middle trapezius chart at a measured low
angle with existing scapular owner controls. Original stock motion and
free source bone-ray transport are comparison guides only; never new
owners or a coverage demand. Full ambient material and monotonic gate."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,time
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
def load(n,p):s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
t=load('t','research/20261231-1400/trap-grid-screen1400.py');ar=load('ar','research/20261231-1000/component-grid-area1000.py');g=t.g;D=t.D;H=t.H;S=t.S;P=D/'neighbor-raw1430';R=Path('/tmp/stock-component1000');k='v59TrapMiddle';a=int(sys.argv[1]);h=float(sys.argv[2]);ts=time.time();tag=f'middle-separate-a{a}-h{h:g}-1430'
s=json.load(open(R/'receipt.json'));r=next(x for x in s['source']if x['id']==k);p=next(x for x in s['poses']if x['angle']==a);rig=p['meta']['bones'];f=r['files']
def rd(path,t,sha=None):
 b=path.read_bytes()
 if sha:assert H(b)==sha
 return np.frombuffer(b,t)
X=rd(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=rd(P/f'{k}-faces.bin','<u4').reshape(-1,3);parent=rd(P/f'{k}-parent.bin','<u4');w=rd(R/'reference'/f['weights']['name'],'<f4',f['weights']['sha']).astype(float);c=rd(R/'reference'/f['rest']['name'],'<f4',f['rest']['sha']).reshape(-1,3).astype(float)/S;Q=rd(R/p['files'][k]['name'],'<f4',p['files'][k]['sha']).reshape(-1,3).astype(float)/S;C=w[parent]==1;assert not(w==0).any() and C.sum()==276 and (w==1).sum()==163
def tx(k,v):
 q=rig[k];return Rotation.from_quat(q['q']).apply(v-np.array(q['rest'])/S)+np.array(q['p'])/S
guide=X+Q[parent]-c[parent];guide[C]=tx('scapula',X[C]);want=(tx('scapula',c[w==1])*S).astype('<f4');assert np.array_equal(want,(Q[w==1]*S).astype('<f4'))
rs=json.load(open(D/'lower-all-source1430.json'));ray=[x for x in rs['witnesses']if x['angle']==a and x['bone']=='clavicle'and x['sourceMuscle']==k and x['sourceFirstMm']<=20 and not C[F[x['sourceTriangle']]].any()]
vmap={}
for x in ray:
 p0=np.array(x['sourcePointMm']);vmap.setdefault(tuple(np.floor(p0).astype(int)),[]).append(p0)
V=np.array([np.mean(v,axis=0)for _,v in sorted(vmap.items())]);tar=tx('clavicle',V);assert len(V)>0
lo=np.floor(X.min(0)/h)*h-h;hi=np.ceil(X.max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node);j,w0=g.weights(X,lo,n,h);jc,wc=g.weights(c[w==1],lo,n,h);fixed=np.union1d(j[C][w0[C]>1e-12],jc[wc>1e-12]);free=np.setdiff1d(np.arange(N),fixed);J=g.J;ia,ib=g.tetra_edges(n);K=g.graph(ia,ib,N);rot=Rotation.from_quat(rig['scapula']['q']);T=Rotation.from_rotvec(rot.as_rotvec()*.5).as_matrix();ref=tx('scapula',node);Y0=ref.copy();mu=1.e-5
rv,rw=g.weights(V,lo,n,h)
def mat(j,w):return coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr()
W=mat(j,w0);A0=mat(rv,rw);area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass=np.maximum(mass,1e-12);mass*=1000/mass.sum();L=W.T@diags(mass)@W;rhs=W.T@(mass[:,None]*guide);R0=A0.T@A0*(1000/len(V));r0=A0.T@tar*(1000/len(V))
def assess(Y):
 B=T.T@J(Y,ia,ib,h);m=ar.met(J(Y,ia,ib,h));v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];z=W@Y;rc=A0@Y;pc=np.einsum('ij,ijk->ik',wc,Y[jc]);p=(z[C]*S).astype('<f4');assert np.array_equal(p,(tx('scapula',X[C])*S).astype('<f4'))and np.array_equal((pc*S).astype('<f4'),want)
 u=np.linalg.norm(z-guide,axis=1);m.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()),guideRMSMm=float(np.sqrt(np.mean(u*u))),rayRMSMm=float(np.sqrt(np.mean(np.sum((rc-tar)**2,axis=1)))),originLowWeightRMSMm=float(np.sqrt(np.mean(u[w[parent]<.2]**2)))if (w[parent]<.2).any()else None);return m
def good(q):return not(q['badTets']or q['monoBad'])
hist=[];selected={}
def test(Y,label,rayweight):
 q=assess(Y);hist.append({'label':label,'rayWeight':rayweight,**q});print(label,q['badTets'],q['monoBad'],round(q['guideRMSMm'],3),round(q['rayRMSMm'],3),flush=True)
 if good(q):
  score=q['guideRMSMm']**2+(q['rayRMSMm']**2*rayweight if rayweight else 0);old=selected.get(rayweight)
  if old is None or score<old[0]:selected[rayweight]=(score,Y.copy(),q,label)
 return q
for rayweight in [0,.25,1.,3.]:
 test(Y0,'rigid',rayweight)
 for weight in [.005,.02,.08,.25,1.,3.,10.]:
  A=K+weight*(L+rayweight*R0)+diags(np.full(N,mu));b=K@ref+weight*(rhs+rayweight*r0)+mu*ref;Y=ref.copy();Y[free]=splu(A[free][:,free].tocsc()).solve(b[free]-A[free][:,fixed]@ref[fixed]);q=test(Y,f'fit-{weight:g}-ray{rayweight:g}',rayweight)
  if not good(q):
   base=selected[rayweight][1]
   for alpha in [.25,.5,.75]:test(base+alpha*(Y-base),f'fit-{weight:g}-ray{rayweight:g}-blend{alpha}',rayweight)
rec={'scope':__doc__,'angle':a,'h':h,'rawSourceSHA':H(X.tobytes()),'sourceFacesSHA':H(F.tobytes()),'rawScapularPins':int(C.sum()),'coarseVirtualScapularPins':int((w==1).sum()),'rayRows':len(ray),'rayBins':len(V),'sourceRayTarget':{'sourceMm':V.tolist(),'transportTargetMm':tar.tolist()},'sourceRaySoftNotPin':True,'history':hist,'selected':[],'releaseReady':False}
for weight,(score,Y,q,label)in selected.items():
 f0=D/(f'{tag}-ray{weight:g}.npz');np.savez_compressed(f0,lo=lo,n=n,step=h,field=Y,referenceRotation=T,pinScapula=fixed);rec['selected'].append({'mode':f0.stem,'rayWeight':weight,'label':label,'metrics':q,'fieldSHA':H(Y.tobytes()),'fileSHA':H(f0.read_bytes())})
(D/(tag+'.json')).write_text(json.dumps(rec,indent=2))
