"""Joint source-near harmonic lift with exact owner row constraints at each
numerical homotopy target. Each independent chart retains original material
gate. Soft map-agreement rows selected strictly where both endpoints lie
in retained chart cells. Intermediate target interpolation is computational
only, not actual movement. Contact and visual clearance still separate.
"""
import importlib.util,sys,time,json,numpy as np
from pathlib import Path
from scipy.sparse import block_diag,coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
def load(name,file):
 s=importlib.util.spec_from_file_location(name,file);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat','research/20261231-1000/component-material1000.py');p=mat.p;g=p.g
near=load('near','research/20261231-1130/near-source-coupling1130.py')
from types import SimpleNamespace
O=Path('../grid1100');D=Path('../grid1130');t0=time.time()
strength=float(sys.argv[1]);iters=int(sys.argv[2]);stepStart=float(sys.argv[3]);tag=f'joint-hom-fixed-h8-c{strength:g}'
charts={};node0=[];Ks=[];offset=[0];rows=[];targetfunc=[]
b=g.rigs[90]
for c,h,ph in [(0,16,(0,0,0)),(7,8,(1,1,0)),(8,16,(0,0,0))]:
 lo,n,node,ix,pin,po,support,V,d1,info=p.constraint(c,'fixed',h,ph,90)
 x=np.load(O/f'cont-g{c}-fixed-h{h}-p{"".join(map(str,ph))}.npz')
 assert np.array_equal(lo,x['lo']) and np.array_equal(n,x['n']) and info['targetResidualMm']<5e-8
 occ=x['retained'];boundary=x['boundary'];ia0,ib0=g.tetra_edges(n);sel=np.tile(occ.ravel(),6);surf=np.tile(boundary.ravel(),6)[sel];ia,ib=ia0[sel],ib0[sel]
 K=g.graph(ia,ib,len(node))+.05*g.graph(ia0,ib0,len(node))+diags(np.full(len(node),1e-6))
 Xpin=g.X[pin];pj,pw=g.weights(Xpin,lo,n,h);B=np.zeros((len(pin),len(support)))
 for r in range(len(pin)):
  for j,w in zip(pj[r],pw[r]):
   if w>1e-14:B[r,np.searchsorted(support,j)]+=w
 U,Sv,W=np.linalg.svd(B,full_matrices=False);rank=len(V);assert np.allclose(V,W[:rank],atol=1e-12,rtol=1e-12)
 ch=SimpleNamespace(c=c,h=h,lo=lo,n=n,ix=ix,pin=pin,po=po,support=support,V=V,d1=d1,B=B,U=U[:,:rank],S=Sv[:rank],Xpin=Xpin,ia=ia,ib=ib,surf=surf,N=len(node),occ=occ,boundary=boundary,K=K)
 charts[c]=ch;node0.append(node);Ks.append(K);offset.append(offset[-1]+len(node))
offset=np.array(offset);node0=np.concatenate(node0);N=len(node0)
class Model:
 pass
m=Model();m.g=g;m.charts=charts
zc=np.load(D/'source-coupling1130.npz');ok=np.ones(len(zc['a']),bool)
for c,ch in charts.items():
 r,s=np.where(zc['groups']==c)
 a=np.floor((zc['a'][r]-ch.lo)/ch.h).astype(int);q=np.floor((zc['b'][r]-ch.lo)/ch.h).astype(int)
 ok[r]&=ch.occ[tuple(a.T)]&ch.occ[tuple(q.T)]
filtered=D/'source-coupling-retained1130.npz'
np.savez_compressed(filtered,**{k:zc[k][ok]for k in zc.files});C=near.Coupling(m,filtered)
ri=[];ci=[];vv=[]
for i,(c,ch) in enumerate(charts.items()):
 r,s,j,w,k,v=C.maps[c];sign=1-2*s
 for J,W in [(j,w),(k,v)]:
  ri.extend(np.repeat(r,4));ci.extend((J+offset[i]).ravel());vv.extend((.5*sign[:,None]*W).ravel())
Cmat=coo_matrix((vv,(ri,ci)),shape=(len(C.groups),N)).tocsr()
assert np.abs(Cmat@node0).max()<1e-11
K=block_diag(Ks,format='csc')+strength*(Cmat.T@diags(C.weights)@Cmat).tocsc()
# Joint exact constraint row matrix.
ct=[];cc=[];rr=[];nrow=0
for i,(c,ch)in enumerate(charts.items()):
 for j,row in enumerate(ch.V):
  rr.extend([nrow+j]*len(row));cc.extend(ch.support+offset[i]);ct.extend(row)
 nrow+=len(ch.V)
E=coo_matrix((ct,(rr,cc)),shape=(nrow,N)).tocsr();fac=splu(K);P0=fac.solve(E.T.toarray());S=E@P0;sf=cho_factor((S+S.T)*.5)
def lift(d):return P0@cho_solve(sf,d)
def split(v):return {c:v[offset[i]:offset[i+1]] for i,c in enumerate(charts)}
def targets(t):
 D=[];dest={}
 for c,ch in charts.items():
  x=ch.Xpin.copy()
  for k,key in [(1,'scapula'),(2,'humerus')]:
   r=b[key];rot=Rotation.from_quat(r['q']);a=np.asarray(r['rest'])/g.S;j=np.asarray(r['p'])/g.S
   s=ch.po==k;x[s]=Rotation.from_rotvec(rot.as_rotvec()*t).apply(ch.Xpin[s]-a)+a+t*(j-a)
   if t==1:x[s]=g.transform(ch.Xpin[s],k,b)
  d=(ch.U.T@x)/ch.S[:,None]
  if t==1:assert np.abs(d-ch.d1).max()<1e-8;d=ch.d1.copy()
  assert np.abs(ch.B@(ch.V.T@d)-x).max()<5e-8
  D.append(d);dest[c]=x
 return np.concatenate(D),dest
def project(Y,d):
 Y=Y.copy();k=0
 for i,(c,ch)in enumerate(charts.items()):
  a=offset[i]+ch.support;rows=d[k:k+len(ch.V)];Y[a]+=ch.V.T@(rows-ch.V@Y[a]);k+=len(ch.V)
 return Y
def gradproject(G):
 G=G.copy()
 for i,(c,ch)in enumerate(charts.items()):
  a=offset[i]+ch.support;G[a]-=ch.V.T@(ch.V@G[a])
 return G
def met(Y):
 q=split(Y);mm={c:mat.metrics(g.J(q[c],ch.ia,ch.ib,ch.h),ch.surf)for c,ch in charts.items()};diff=Cmat@Y;loss=float(np.sum(C.weights[:,None]*diff**2));return {'material':mm,'bad':sum(x['badTets']for x in mm.values()),'inversions':sum(x['negativeDetTets']for x in mm.values()),'violation':sum(x['sumViolationSquared']for x in mm.values()),'nearRMSmm':float(np.sqrt(np.mean(np.sum(diff**2,1)))),'nearWeightedLoss':loss}
def optimize(prev,t):
 d,dest=targets(t);seed=project(prev+lift(d-E@prev),d);q=met(seed)
 if not q['bad']:return seed,q,0
 def hinge(x,L=.515,H=1.985):
  z=np.minimum(x-L,0)+np.maximum(x-H,0);return z*z,2*z
 def obj(x):
  Y=project(x.reshape(N,3),d);G=np.zeros_like(Y);value=0.
  for i,(c,ch)in enumerate(charts.items()):
   y=Y[offset[i]:offset[i+1]];J=g.J(y,ch.ia,ch.ib,ch.h);u,s,v=np.linalg.svd(J,full_matrices=False);det=np.linalg.det(J)
   loss,ds=hinge(s);value+=loss.sum();amin=s[:,1]*s[:,2];amax=s[:,0]*s[:,1];l1,dl=hinge(amin);l2,dh=hinge(amax);dl*=ch.surf;dh*=ch.surf;value+=(l1[ch.surf]+l2[ch.surf]).sum()
   ds[:,0]+=dh*s[:,1];ds[:,1]+=dh*s[:,0]+dl*s[:,2];ds[:,2]+=dl*s[:,1]
   grad=(u*ds[:,None,:])@v;ld,dd=hinge(det);value+=ld.sum();cof=np.stack([np.cross(J[:,:,1],J[:,:,2]),np.cross(J[:,:,2],J[:,:,0]),np.cross(J[:,:,0],J[:,:,1])],axis=2);grad+=dd[:,None,None]*cof
   edge=grad.transpose(0,2,1).reshape(-1,3)/ch.h;aa=ch.ia.ravel();bb=ch.ib.ravel()
   G[offset[i]:offset[i+1]]=np.stack([np.bincount(bb,weights=edge[:,k],minlength=ch.N)-np.bincount(aa,weights=edge[:,k],minlength=ch.N)for k in range(3)],1)
  # Preserve coherent joint lift rather than imposing a new contact gate.
  # Reg low enough to let material gate dominate.
  Z=Y-seed;Kz=K@Z;reg=1e-7;value+=reg*np.sum(Z*Kz);G+=2*reg*Kz
  return float(value),gradproject(G).ravel()
 best=seed;bestq=q;i=0
 class Stop(Exception):pass
 def key(q):return(q['inversions'],bool(q['bad']),q['violation'],q['nearRMSmm'])
 def cb(x):
  nonlocal i,best,bestq
  i+=1
  if i%5:return
  Y=project(x.reshape(N,3),d);r=met(Y)
  if key(r)<key(bestq):best=Y;bestq=r
  if not r['bad']:best=Y;bestq=r;raise Stop()
 try:
  z=minimize(obj,seed.ravel(),jac=True,method='L-BFGS-B',callback=cb,options={'maxiter':iters,'ftol':1e-13,'gtol':1e-7,'maxls':25,'maxcor':10})
  Y=project(z.x.reshape(N,3),d);r=met(Y)
  if key(r)<key(bestq):best=Y;bestq=r
 except Stop:pass
 return best,bestq,i
t=0.;prev=node0.copy();step=stepStart;history=[]
assert not met(prev)['bad']
while t<1-1e-12:
 nxt=min(t+step,1.);Y,q,i=optimize(prev,nxt);good=not q['bad'];history.append({'t':nxt,'step':step,'accept':good,'iters':i,**q});print(tag,'t',round(nxt,5),'ok',good,'bad',q['bad'],'inv',q['inversions'],'near',round(q['nearRMSmm'],3),'iter',i,'sec',round(time.time()-t0,1),flush=True)
 if good:prev=Y;t=nxt;step=min(stepStart,step*1.5)
 else:
  step/=2
  if step<1/128:break
 if time.time()-t0>520:print('Numerical time cap reached',flush=True);break
res={'scope':__doc__,'mode':'fixed','h7':8,'reached':t,'couplingStrength':strength,'retainedCorrespondences':int(ok.sum()),'final':met(prev),'history':history,'releaseReady':False,'seconds':time.time()-t0}
if t==1:
 _,dest=targets(1);parts=[];allX=g.X0.copy()
 for c,ch in charts.items():
  f=split(prev)[c];j,w=g.weights(g.X[ch.ix],ch.lo,ch.n,ch.h);pos=(np.einsum('ij,ijk->ik',w,f[j])*g.S).astype('<f4');assert np.array_equal(pos[np.searchsorted(ch.ix,ch.pin)],(dest[c]*g.S).astype('<f4'));allX[ch.ix]=pos
  path=O/f'{tag}-g{c}.npz';np.savez_compressed(path,lo=ch.lo,n=ch.n,step=ch.h,field=f,sourceIndices=ch.ix,position=pos,retained=ch.occ,boundary=ch.boundary);parts.append({'group':c,'file':path.name,'sha':g.H(path.read_bytes()),'fieldSHA':g.H(f.tobytes()),'pinF32Exact':True})
 allX.tofile(O/(tag+'.f32'));res['files']=parts;res['combinedSHA']=g.H(allX.tobytes())
(O/(tag+'.json')).write_text(json.dumps(res,indent=2));print(tag,'DONE',t,res['seconds'],flush=True)
