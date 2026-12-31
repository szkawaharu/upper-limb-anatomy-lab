"""Common ambient chart for high upper trap plus neighboring levator /
rhomboids without the incompatible middle-trap scapular owner. Existing
raw and virtual owner pins exactly preserved. Stock motion guide is soft,
not new insertion. Compare shape/guide fit, exact later. No release."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,importlib.util,time,sys
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
t=load('tr','research/20261231-1400/trap-grid-screen1400.py');ar=load('ar','research/20261231-1000/component-grid-area1000.py');g=t.g;D=t.D;S=t.S;H=t.H;P=D/'neighbor-raw1430';R=Path('/tmp/stock-component1000')
angle=int(sys.argv[1]);h=float(sys.argv[2]) if len(sys.argv)>2 else 24.;ph={24:'001',16:'100',12:'000'}[int(h)];phase=np.array(list(map(int,ph)))*h/2;label=f'common-subset-{angle}-h{h:g}-1430';ts=time.time()
refZ=np.load(D/('trap-ambient-h24-p001-w0-boneguard-neighbor.npz' if angle in [135,171] else f'trap-sampled-{angle}.npz'));z=refZ if h==24 else np.load(D/f'traphom-h{h:g}-p{ph}.npz');assert h==24 or angle==135;oldNode=np.indices(tuple(z['n'])).reshape(3,-1).T*h+z['lo'];oldY=z['field'];T=z['referenceRotation']
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==angle);rig=pose['meta']['bones'];rr=json.load(open(P/'receipt.json'))
def tx(k,V):
 if k=='trunk':return V.copy()
 q=rig[k];return Rotation.from_quat(q['q']).apply(V-np.array(q['rest'])/S)+np.array(q['p'])/S
def read(p,d,q=None):
 b=p.read_bytes()
 if q:assert H(b)==q
 return np.frombuffer(b,d)
src={};trapG=np.einsum('ij,ijk->ik',g.weights(t.X,refZ['lo'],refZ['n'],float(refZ['step']))[1],refZ['field'][g.weights(t.X,refZ['lo'],refZ['n'],float(refZ['step']))[0]])
src['v59TrapUpper']={'X':t.X,'F':t.F,'C':t.C,'guide':trapG,'pinTarget':np.where((t.C==2)[:,None],tx('clavicle',t.X),t.X),'w':np.zeros(len(t.X)),'raw':True}
for r in rr['rows']:
 k=r['id']
 if k=='v59TrapMiddle':continue
 p=next(x for x in sr['source']if x['id']==k);f=p['files']
 V=read(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=read(P/f'{k}-faces.bin','<u4').reshape(-1,3);parent=read(P/f'{k}-parent.bin','<u4')
 c=read(R/'reference'/f['rest']['name'],'<f4',f['rest']['sha']).reshape(-1,3).astype(float)/S;w=read(R/'reference'/f['weights']['name'],'<f4',f['weights']['sha']).astype(float);q=read(R/pose['files'][k]['name'],'<f4',pose['files'][k]['sha']).reshape(-1,3).astype(float)/S
 assert not (w==1).any(),k # incompatible scap owner not in this subset
 C=np.where(w[parent]==0,1,0);guide=V+q[parent]-c[parent];guide[C!=0]=V[C!=0]
 # Retain virtual coarse owner constraints explicitly.
 src[k]={'X':V,'F':F,'C':C,'guide':guide,'pinTarget':V,'w':w[parent],'raw':True}
 src[k+'/virtual']={'X':c,'F':None,'C':np.where(w==0,1,0),'guide':q,'pinTarget':c,'w':w,'raw':False}
allV=np.concatenate([x['X'] for x in src.values()]+[oldNode]);lo=np.floor((allV.min(0)-phase)/h)*h+phase;hi=np.ceil((allV.max(0)-phase)/h)*h+phase;lo=np.minimum(lo,z['lo']);hi=np.maximum(hi,oldNode.max(0));n=np.rint((hi-lo)/h).astype(int)+1
# Add one cell for geometry closest to a new boundary, keeping prior lattice.
lo=np.minimum(lo,np.floor((np.concatenate([x['X']for x in src.values()]).min(0)-phase)/h)*h+phase-h);hi=np.maximum(hi,np.ceil((np.concatenate([x['X']for x in src.values()]).max(0)-phase)/h)*h+phase+h);n=np.rint((hi-lo)/h).astype(int)+1
node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node);own=np.zeros(N,np.uint8)
for k,r in src.items():
 j,w=g.weights(r['X'],lo,n,h);r['j']=j;r['wgt']=w
 for c in [1,2]:
  ids=np.unique(j[(r['C'][:,None]==c)&(w>1e-12)]);assert not np.any((own[ids]!=0)&(own[ids]!=c)),(k,c);own[ids]=c
fixed=np.flatnonzero(own);free=np.flatnonzero(own==0);tar=node.copy();tar[own==2]=tx('clavicle',node[own==2]);ia,ib=g.tetra_edges(n);K=g.graph(ia,ib,N);a=ia.ravel();b=ib.ravel();mu=1e-5
ix=np.ravel_multi_index(np.rint((oldNode-lo)/h).astype(int).T,tuple(n));assert np.array_equal(node[ix],oldNode);assert np.max(np.abs(tar[ix[np.r_[z['pinTrunk'],z['pinClavicle']]]]-oldY[np.r_[z['pinTrunk'],z['pinClavicle']]]))<1e-10
# Extend displacement harmonically from prior chart nodes and all new owner
# constraints. Newly constrained trunk nodes remain exact, not old free values.
B=np.union1d(ix,fixed);E=np.setdiff1d(np.arange(N),B);Y=node.copy();Y[ix]=oldY;Y[fixed]=tar[fixed]
if len(E):Y[E]=node[E]+splu((K[E][:,E]+diags(np.full(len(E),mu))).tocsc()).solve(-(K[E][:,B]@(Y[B]-node[B])))
def assess(Y):
 J=g.J(Y,ia,ib,h);r=ar.met(J);B=T.T@J;v=np.linalg.eigvalsh((B+B.transpose(0,2,1))*.5)[:,0];r.update(monoBad=int((v<.012).sum()),monoMin=float(v.min()))
 q=[]
 for k,u in src.items():
  d=np.einsum('ij,ijk->ik',u['wgt'],Y[u['j']]);f=u['guide'];err=np.linalg.norm(d-f,axis=1);sel=u['C']!=0;exact=np.array_equal((d[sel]*S).astype('<f4'),(u['pinTarget'][sel]*S).astype('<f4'))
  assert exact,(k,int(np.any((d[sel]*S).astype('<f4')!=(u['pinTarget'][sel]*S).astype('<f4'),axis=1).sum()))
  q.append({'id':k,'guideRMSMm':float(np.sqrt(np.mean(err**2))),'guideMaxMm':float(err.max()),'highWeightGuideRMSMm':float(np.sqrt(np.mean(err[u['w']>.8]**2)))if (u['w']>.8).any()else None,'pinsExact':exact,'pins':int(sel.sum())})
 r['guide']=q;return r
def good(q):return not(q['badTets']or q['monoBad'])
def score(q):return sum(r['guideRMSMm']**2 for r in q['guide']if r['id'].endswith('/virtual'))+3*q['guide'][0]['guideRMSMm']**2
# Pure harmonic option from all fixed points, then blend towards original
# high field extension. Independently shape screen and preserve fixed nodes.
Y0=node.copy();Y0[fixed]=tar[fixed];Y0[free]+=splu((K[free][:,free]+diags(np.full(len(free),mu))).tocsc()).solve(-K[free][:,fixed]@(Y0[fixed]-node[fixed]))
hist=[];best=None;bestq=None;seeds=[]
def test(Y,name):
 global best,bestq
 q=assess(Y);hist.append({'name':name,**q});seeds.append((name,Y.copy(),q));print(name,q['badTets'],q['monoBad'],[(x['id'],round(x['guideRMSMm'],2),None if x['highWeightGuideRMSMm']is None else round(x['highWeightGuideRMSMm'],2))for x in q['guide']],flush=True)
 if good(q) and (bestq is None or score(q)<score(bestq)):best=Y.copy();bestq=q
 return q
for alpha in [0,.25,.5,.75,1.]:test(Y0*(1-alpha)+Y*alpha,f'extend{alpha}')
# Weighted smooth guide fit; actual inherited endpoint controls remain exact.
W=[];G=[];mass=[]
for k,u in src.items():
 if not u['raw']:continue
 j,w=u['j'],u['wgt'];V=u['X'];F=u['F'];r=np.linalg.norm(np.cross(V[F[:,1]]-V[F[:,0]],V[F[:,2]]-V[F[:,0]]),axis=1)/2;m=np.bincount(F.ravel(),weights=np.repeat(r/3,3),minlength=len(V));m=np.maximum(m,1e-12);m*=1+2*u['w']**4;m*= (3 if k=='v59TrapUpper' else 1)*1000/m.sum()
 W.append(coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr());G.append(u['guide']);mass.append(m)
L=K*0;rhs=np.zeros_like(node)
for W0,G0,m in zip(W,G,mass):
 L=L+W0.T@diags(m)@W0;rhs+=W0.T@(m[:,None]*G0)
for weight in [.005,.02,.08,.25,1.]:
 A=K+weight*L+diags(np.full(N,mu));Q=node.copy();Q[fixed]=tar[fixed];Q[free]=splu(A[free][:,free].tocsc()).solve((K@node+weight*rhs+mu*node)[free]-A[free][:,fixed]@Q[fixed]);q=test(Q,f'guide{weight}')
 if best is not None and not good(q):
  st=best.copy()
  for alpha in [.125,.25,.5,.75]:test(st+(Q-st)*alpha,f'guide{weight}-blend{alpha}')

# Direct full-domain material repair of the guide-weighted fields. No
# shape band weakened. Hinge reserve is tighter than final acceptance.
I=np.eye(3);L0=.515;U0=1.985;N0=len(node)
def pd(M):
 p0=M[:,0,0];p1=p0*M[:,1,1]-M[:,0,1]**2
 p2=M[:,0,0]*(M[:,1,1]*M[:,2,2]-M[:,1,2]**2)-M[:,0,1]*(M[:,0,1]*M[:,2,2]-M[:,0,2]*M[:,1,2])+M[:,0,2]*(M[:,0,1]*M[:,1,2]-M[:,0,2]*M[:,1,1])
 return (p0>1e-9)&(p1>1e-9)&(p2>1e-9)
def hinge(x):
 z=np.minimum(x-L0,0)+np.maximum(x-U0,0);return z*z,2*z
for seedName in ['guide0.08','guide0.25','guide1.0','extend0.25']:
 seed=next(x[1]for x in seeds if x[0]==seedName);count=0;status='maxiter';found=[False]
 def unpack(x):
  v=tar.copy();v[free]=x.reshape(-1,3);return v
 def obj(x):
  Y=unpack(x);A=g.J(Y,ia,ib,h);gr=A.transpose(0,2,1)@A;det=np.linalg.det(A);cs=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2);cg=cs.transpose(0,2,1)@cs;ok=pd(gr-L0*L0*I)&pd(U0*U0*I-gr)&(det>L0+1e-8)&(det<U0-1e-8)&pd(cg-L0*L0*I)&pd(U0*U0*I-cg)
  use=~ok;loss=0.;DG=np.zeros_like(A)
  if use.any():
   Z=A[use];u,s,v=np.linalg.svd(Z,full_matrices=False);dt=det[use];l,ds=hinge(s);loss+=l.sum();amin=s[:,1]*s[:,2];amax=s[:,0]*s[:,1];l1,dl=hinge(amin);l2,dh=hinge(amax);loss+=(l1+l2).sum();ds[:,0]+=dh*s[:,1];ds[:,1]+=dh*s[:,0]+dl*s[:,2];ds[:,2]+=dl*s[:,1];ld,dd=hinge(dt);loss+=ld.sum();DG[use]=(u*ds[:,None,:])@v+dd[:,None,None]*cs[use]
  B0=T.T@A;Z=(B0+B0.transpose(0,2,1))*.5;use=~pd(Z-.035*I)
  if use.any():
   e,v=np.linalg.eigh(Z[use]);err=np.minimum(e-.035,0);loss+=np.sum(err*err);DG[use]+=T@((v*(2*err)[:,None,:])@v.transpose(0,2,1))
  edge=DG.transpose(0,2,1).reshape(-1,3)/h;G0=np.stack([np.bincount(b,weights=edge[:,k],minlength=N)-np.bincount(a,weights=edge[:,k],minlength=N)for k in range(3)],1)
  d=Y-seed;Kz=K@d;reg=1e-6;loss+=reg*np.sum(d*Kz)/(h*h);G0+=2*reg*Kz/(h*h);loss+=1e-8*np.sum(d*d)/(h*h);G0+=2e-8*d/(h*h)
  return float(loss),G0[free].ravel()
 class Stop(Exception):pass
 def cb(x):
  global count
  count+=1
  if count%10:return
  q=assess(unpack(x))
  if count%30==0:print('repair',seedName,count,q['badTets'],q['monoBad'],'sec',round(time.time()-ts),flush=True)
  if good(q):
   test(unpack(x),f'repair-{seedName}-{count}');found[0]=True;raise Stop
 try:
  opt=minimize(obj,seed[free].ravel(),jac=True,method='L-BFGS-B',callback=cb,options={'maxiter':460,'ftol':1e-13,'gtol':1e-8,'maxls':25,'maxcor':12});test(unpack(opt.x),f'repair-{seedName}-final')
 except Stop:pass
 if time.time()-ts>340:break
q={'scope':__doc__,'angle':angle,'lo':lo.tolist(),'n':n.tolist(),'step':h,'nodes':N,'tets':len(ia),'rawAndVirtualSameOwner':{str(x):int((own==x).sum())for x in [1,2]},'history':hist,'releaseReady':False,'seconds':time.time()-ts}
if best is not None:
 q['selected']=bestq;q['fieldSHA']=H(best.tobytes());f=D/(label+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=best,referenceRotation=T,pinTrunk=np.flatnonzero(own==1),pinClavicle=np.flatnonzero(own==2));q['fileSHA']=H(f.read_bytes())
(D/(label+'.json')).write_text(json.dumps(q,indent=2))
