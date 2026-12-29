"""Diagnostic recovery of local positive determinant margin at a fixed numerical checkpoint.
No physical joint advance, no production/clinical acceptance. Exact source/attachment checks."""
from pathlib import Path as P
import numpy as np,json,hashlib
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation,Slerp
from determinant_guard0930 import determinant_coefficients,positive_segment,optimize_guarded,EPS
D=P('recovery1229-0730');O=P('recovery1229-0830');R=P('recovery1229-0930');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();data=[]
for n in ['teresMinor','infraspinatus','posteriorDeltoid']:
 if n=='posteriorDeltoid':
  z=np.load(O/'map/posterior-full-source.npz');V=z['positionsMm'];F=z['faces'];Y=np.fromfile(O/'map/posterior-raw-core2-DQS-0.f32','<f4').reshape(-1,3).astype(float)/s;o=z['origin'];i=z['insertion']
 else:
  z=np.load(D/f'{n}-source.npz');V=z['source'];F=z['faces'];Y=np.fromfile(D/f'0-{n}-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s;q=np.load(D/f'{n}-bindings.npz');o=q['origin'];i=q['insertion']
 anatomy=o|i;surface=np.zeros(len(V),bool);parts=[V.copy()];ele=[];off=len(V);slices={};ne=0
 for v in ['boundary','volume20']:
  t=np.load(D/'tetra'/f'{v}-tets.npz' if n=='teresMinor' else P('recovery1229-0800/infra')/f'{v}-tets.npz' if n=='infraspinatus' else O/'tetra'/f'original-{v}-tets.npz');W=t['nodesMm'];E=t['elements'].astype(int);I=t['tetBoundaryIndices'];idx=t['sourceBoundaryIndices'];assert np.max(abs(W[I]-V[idx]))<1e-8
  inter=np.setdiff1d(np.arange(len(W)),I);mp=np.empty(len(W),int);mp[I]=idx;mp[inter]=np.arange(off,off+len(inter));off+=len(inter);parts.append(W[inter]);ele.append(mp[E]);slices[v]=slice(ne,ne+len(E));ne+=len(E)
  if 'surfaceOnlyIndices' in t.files:surface[t['surfaceOnlyIndices']]=True
 data.append({'name':n,'V':V,'F':F,'Y':Y,'W':np.concatenate(parts),'E':np.concatenate(ele),'pin':anatomy|surface,'anatomy':anatomy,'surface':surface,'origin':o,'insertion':i,'slices':slices})
W=np.concatenate([d['W']for d in data]);E=[];P0=[];offset=0;eo=0;goal=W.copy()
for d in data:
 d['vid']=offset+np.arange(len(d['V']));d['eoff']=eo;E.append(d['E']+offset);P0.extend(d['vid'][d['pin']]);goal[d['vid']]=d['Y'];offset+=len(d['W']);eo+=len(d['E'])
E=np.concatenate(E);P0=np.asarray(P0);free=np.setdiff1d(np.arange(len(W)),P0)
c=R/'feasible/checkpoint.npz';receipt=json.load(open(R/'feasible/checkpoint.json'));assert H(c.read_bytes())==receipt['nodesSHA'];z=np.load(c);X=z['nodesMm'];assert np.array_equal(z['elements'],E)
dX=np.stack([W[E[:,i]]-W[E[:,0]]for i in [1,2,3]],axis=2);vol=abs(np.linalg.det(dX))/6;inv=np.linalg.inv(dX);G=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=(.5*vol)[:,None,None]*np.einsum('nik,njk->nij',G,G);rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr();Hf=splu((K[free][:,free]+diags(np.maximum(K.diagonal()[free]*1e-7,1e-8))).tocsc());Kp=K[free][:,P0].tocsr()
def deform(X):return np.einsum('tki,tkl->til',X[E],G)
def cofactor(A):return np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2)
fr=next(x for x in json.load(open('recovery1229-0700/procedural/receipt.json'))['frames']if x['elev']==0);p=fr['meta']['bones']
def rigid(a):
 rows=[]
 for d in data:
  T=d['V'].copy();so=d['surface']&~d['anatomy'];T[so]+=(d['Y'][so]-T[so])*a
  for mask,k in [(d['origin'],'scapula'),(d['insertion'],'humerus')]:
   q=p[k];rest=np.asarray(q['rest'])/s;pos=np.asarray(q['p'])/s;rot=Slerp([0,1],Rotation.from_quat([[0,0,0,1],q['q']]))([a]);T[mask]=rot.apply(T[mask]-rest)+rest+a*(pos-rest)
  rows.append(T[d['pin']])
 return np.concatenate(rows)
a=receipt['a'];assert np.max(abs(rigid(a)-X[P0]))<1e-8
def predict(A,da):
 pg=rigid(a+da);T=A.copy();T[free]+=Hf.solve(-Kp@(pg-A[P0]));T[P0]=pg;J=np.linalg.det(deform(T));cert=positive_segment(determinant_coefficients(deform(A),deform(T-A)),1.);return T,J,cert
def summary(A):
 J=np.linalg.det(deform(A));return {'minJ':float(J.min()),'nonpositive':int((J<=0).sum()),'under.08':int((J<.08).sum()),'under.05':int((J<.05).sum()),'bandOut':int(((J<.95)|(J>1.05)).sum())}
J=np.linalg.det(deform(X));assert J.min()>EPS and abs(J.min()-receipt['minExactDet'])<1e-8
_,jp,cert=predict(X,.0006006774902343751);assert not cert;bad=np.flatnonzero(jp<=EPS)
fixed=np.zeros(len(X),bool);fixed[P0]=True
def identify(k):
 for d in data:
  for v,sl in d['slices'].items():
   if d['eoff']+sl.start<=k<d['eoff']+sl.stop:return {'muscle':d['name'],'variant':v,'localElement':int(k-d['eoff']-sl.start)}
 return {}
block=[{**identify(k),'globalElement':int(k),'currentJ':float(J[k]),'predJ':float(jp[k]),'sourceVolMm3':float(vol[k]),'fixedVertices':int(fixed[E[k]].sum())}for k in bad]
print('BLOCKERS',json.dumps(block),flush=True)
# A uniform per-low-element loss gives small original sliver elements non-negligible margin;
# this is a numerical diagnostic, not a muscle material law or an acceptance-grade objective.
margin=.08;A0=deform(X);dC=cofactor(A0);zz=np.einsum('tij,tkj->tki',dC,G);take=J<.2
diag=np.zeros(len(X));np.add.at(diag,E[take].ravel(),(zz[take]**2).sum(2).ravel());pre=np.sqrt(diag[free]+.05)
base=X.copy();lam=.05
def fun(u):
 A=base.copy();A[free]+=u.reshape(-1,3)/pre[:,None];B=deform(A);j=np.linalg.det(B);assert (j>EPS).all()
 low=np.maximum(margin-j,0);take=low>0;d=A-base;f=.5*float(low@low)+.5*lam*float((d*d).sum());g=lam*d
 if take.any():
  C=cofactor(B[take]);tmp=np.einsum('tij,tkj->tki',C,G[take])*(-low[take])[:,None,None];np.add.at(g,E[take].ravel(),tmp.reshape(-1,3))
 return f,(g[free]/pre[:,None]).ravel()
u=np.zeros(len(free)*3);f,g=fun(u);r=np.random.default_rng(19).normal(size=u.shape);r/=np.linalg.norm(r);h=1e-6;fd=(fun(u+h*r)[0]-fun(u-h*r)[0])/(2*h);ad=float(g@r);assert abs(fd-ad)<1e-4*max(1.,abs(fd))
res=optimize_guarded(fun,X,free,pre,deform,maxiter=35,gtol=1e-6);Y=X.copy();Y[free]+=res.x.reshape(-1,3)/pre[:,None];assert np.array_equal(X[P0],Y[P0])
tests=[]
for da in [.0006006774902343751,.002,.005,.01,.02]:
 _,j,ok=predict(Y,da);tests.append({'deltaNumerical':da,'minPredJ':float(j.min()),'positiveSegmentCertified':bool(ok)})
out={'scope':__doc__,'numericalA':a,'sourceCheckpointSHA':receipt['nodesSHA'],'blockers':block,'before':summary(X),'after':summary(Y),'maxNodeDisplacementMm':float(np.linalg.norm(Y-X,axis=1).max()),'samePins':True,'gradient':{'fd':fd,'analytic':ad},'optimizer':{'iter':res.nit,'certChecks':res.certificateChecks,'minAcceptedDet':res.minAcceptedDet,'termination':res.message},'predictTests':tests,'releaseReady':False}
(R/'checkpoint-margin.json').write_text(json.dumps(out,indent=2));print('MARGIN',json.dumps(out),flush=True)
