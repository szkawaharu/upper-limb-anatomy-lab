"""Simultaneous source-preserving chart optimization, not a clearance proof.
Use exact witness IDs from two rejected contact ledgers only as diagnostic
separation proposals. Fresh ARAP/harmonic initialization, all original
fixed pin equations retained. Material and source-motion bounds unchanged.
SAT axes are local witnesses: independent exact contact audit mandatory.
"""
from pathlib import Path
import sys,os,importlib.util,numpy as np,json,time
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import minimize
P=Path('research/20261231-1000');D=Path('../grid1000');O=D/'coupled1030';O.mkdir(exist_ok=True)
def load(n,f):
 s=importlib.util.spec_from_file_location(n,P/f);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat','component-material1000.py');p=mat.p;g=p.g;h=16.;mode=os.environ.get('COUPLED_MODE','fixed');assert mode in ['fixed','slide'];a=90
class Chart:
 def __init__(self,c):
  self.c=c;lo,n,node,ix,pin,po,support,V,d,info=p.constraint(c,mode,h,(0,0,0),a)
  assert info['targetResidualMm']<5e-8
  self.lo,self.n,self.node,self.ix,self.pin,self.po,self.support,self.V,self.d=lo,n,node,ix,pin,po,support,V,d
  self.N=N=len(node);F0=g.F[g.grp[g.F[:,0]]==c];F=np.searchsorted(ix,F0)
  occ,surface,proof=mat.o.occupancy(g.X0[ix],F,lo,n,h);self.occ,self.surface=occ,surface
  allia,allib=g.tetra_edges(n);active=np.tile(occ.ravel(),6);self.surf=np.tile(surface.ravel(),6)[active];self.ia,self.ib=ia,ib=allia[active],allib[active]
  Kmat=g.graph(ia,ib,N);self.Kall=Kall=g.graph(allia,allib,N);self.aa=aa=ia.ravel();self.bb=bb=ib.ravel();fac=splu(Kmat+.05*Kall+diags(np.full(N,1e-6)))
  Ct=np.zeros((N,len(V)));Ct[support]=V.T;P0=fac.solve(Ct);ch=cho_factor((V@P0[support]+(V@P0[support]).T)*.5)
  def solve(rhs,target):
   z=fac.solve(rhs);z+=P0@cho_solve(ch,target-V@z[support]);return z
  Xpin=g.X[pin];Ypin=np.empty_like(Xpin)
  for k in [0,1,2]:Ypin[po==k]=g.transform(Xpin[po==k],k,g.rigs[a])
  x0=Xpin.mean(0);y0=Ypin.mean(0);u,s0,v=np.linalg.svd((Xpin-x0).T@(Ypin-y0));T=v.T@u.T
  if np.linalg.det(T)<0:v[-1]*=-1;T=v.T@u.T
  ref=(node-x0)@T.T+y0
  if len(np.unique(po))==1:ref=g.transform(node,int(po[0]),g.rigs[a])
  self.ref=ref;self.Ypin=Ypin
  Y=ref+solve(np.zeros_like(node),d-V@ref[support])
  for _ in range(40):
   A=g.J(Y,ia,ib,h);u,s,v=np.linalg.svd(A);neg=np.linalg.det(u@v)<0;u[neg,:,-1]*=-1;C=u@v;target=C.transpose(0,2,1).reshape(-1,3)*h
   rhs=np.stack([np.bincount(bb,weights=target[:,k],minlength=N)-np.bincount(aa,weights=target[:,k],minlength=N)for k in range(3)],1)
   Y=solve(rhs+.05*Kall@ref+1e-6*ref,d)
  if mode=='slide' and c in [7,8]:
   _,_,_,_,_,_,sp1,V1,d1,inf=p.constraint(c,'fixed',h,(0,0,0),a);assert inf['targetResidualMm']<5e-8
   C1=np.zeros((N,len(V1)));C1[sp1]=V1.T;P1=fac.solve(C1);ch1=cho_factor((V1@P1[sp1]+(V1@P1[sp1]).T)*.5)
   guide=ref+P1@cho_solve(ch1,d1-V1@ref[sp1]);Y=guide+solve(np.zeros_like(node),d-V@guide[support])
  self.Y0=self.project(Y)
 def project(self,Y):
  r=Y.copy();r[self.support]+=self.V.T@(self.d-self.V@r[self.support]);return r
 def gradproject(self,G):
  G[self.support]-=self.V.T@(self.V@G[self.support]);return G
 def scatter(self,j,w,gg):
  val=(w[:,:,None]*gg[:,None,:]).reshape(-1,3);return np.stack([np.bincount(j.ravel(),weights=val[:,k],minlength=self.N)for k in range(3)],1)
 def material(self,Y,reg):
  J=g.J(Y,self.ia,self.ib,h);u,s,v=np.linalg.svd(J,full_matrices=False);det=np.linalg.det(J)
  def hinge(x,L=.515,H=1.985):
   z=np.minimum(x-L,0)+np.maximum(x-H,0);return z*z,2*z
  loss,ds=hinge(s);fun=loss.sum()
  amin=s[:,1]*s[:,2];amax=s[:,0]*s[:,1];l1,d1=hinge(amin);l2,d2=hinge(amax);d1*=self.surf;d2*=self.surf;fun+=(l1[self.surf]+l2[self.surf]).sum()
  ds[:,0]+=d2*s[:,1];ds[:,1]+=d2*s[:,0]+d1*s[:,2];ds[:,2]+=d1*s[:,1]
  grad=(u*ds[:,None,:])@v
  ld,dd=hinge(det);fun+=ld.sum();C=np.stack([np.cross(J[:,:,1],J[:,:,2]),np.cross(J[:,:,2],J[:,:,0]),np.cross(J[:,:,0],J[:,:,1])],axis=2);grad+=dd[:,None,None]*C
  Z=Y-self.ref;K=self.Kall@Z;fun+=reg*np.sum(Z*K)/(h*h);edgeGrad=grad.transpose(0,2,1).reshape(-1,3)/h
  G=np.stack([np.bincount(self.bb,weights=edgeGrad[:,k],minlength=self.N)-np.bincount(self.aa,weights=edgeGrad[:,k],minlength=self.N)for k in range(3)],1)+2*reg*K/(h*h)
  return float(fun),G
 def map(self,Y,x):
  j,w=g.weights(x,self.lo,self.n,h);return np.einsum('ij,ijk->ik',w,Y[j])
charts={c:Chart(c)for c in [0,7,8]};offset=np.cumsum([0]+[m.N for m in charts.values()])
b=np.load(D/'partition16/component-source-partition16-1000.npz');F=b['faces'];parent=b['parent'];facegroup=g.grp[g.F[parent,0]];vg=np.full(len(b['source']),-1,int);vg[:len(g.X)]=g.grp
for k in range(3):np.maximum.at(vg,F[:,k],facegroup)
assert np.all(vg[F]==facegroup[:,None])
X=np.fromfile(D/'part90-fixed/fixed-source-mm.bin','<f8').reshape(-1,3);assert len(X)==len(vg)
# Keep every distinct representative child pair and corresponding axis,
# including the second rejected plane candidate, without merging away evidence.
rows=[]
for name in ['original','contact']:
 z=np.load(P/f'ledger-{mode}-{name}1000.npz');sel=z['hasAxis'];assert sel.all()
 rows.append((z['vertices'],z['axes'],z['parents']))
if os.environ.get('COUPLED_FULL','0')=='1':
 paths=[D/'part90-fixed'/'all-child-witness1030.npz',D/'coupled1030/fixed-w0.003-part'/'all-child-witness1030.npz'] if mode=='fixed' else [D/'part90-guarded-slide'/'all-child-witness1030.npz']
 for path0 in paths:
  z=np.load(path0);assert z['hasAxis'].all();rows.append((z['vertices'],z['axes'],z['parents']))
ids=np.concatenate([q[0]for q in rows]);axis=np.concatenate([q[1]for q in rows]);parents=np.concatenate([q[2]for q in rows]);assert np.allclose(np.linalg.norm(axis,axis=1),1)
if os.environ.get('COUPLED_FULL','0')=='1':
 # Adaptive axes make old orientation duplicates unnecessary; keep every
 # distinct child triangle pair, not merely one per original parent.
 key=np.sort(ids,axis=2).reshape(-1,6);rev=np.r_[np.arange(3,6),np.arange(3)]
 swap=np.array([tuple(a[:3])>tuple(a[3:]) for a in key]);key[swap]=key[swap][:,rev]
 _,sel=np.unique(key,axis=0,return_index=True);ids=ids[sel];axis=axis[sel];parents=parents[sel]
u,iv=np.unique(ids,return_inverse=True);pair=iv.reshape(ids.shape);Xw=X[u].copy()
# True prior bone tangent planes diagnostic. Map points and witness vertices
# together, to differentiate each local material chart consistently.
planes=np.load(D/f'contact-planes90-{mode}.npz')
if os.environ.get('COUPLED_FULL','0')=='1':
 extra=np.load(D/f'extra-contact-planes1030-{mode}.npz');planes={k:np.concatenate([planes[k],extra[k]])for k in ['indices','normal','rhs','bone']}
 # Retain unique (source point, bone) constraints. Actual nearest planes
 # will be refreshed rather than reusing these source diagnostics.
 key=np.stack([planes['indices'].astype(str),planes['bone']],1);_,sel=np.unique(key,axis=0,return_index=True);planes={k:v[sel]for k,v in planes.items()}
pi=planes['indices'];pn=planes['normal'];pr=planes['rhs']
maps={}
for c,ch in charts.items():
 s=np.flatnonzero(vg[u]==c);j,w=g.weights(Xw[s],ch.lo,ch.n,h)
 t=np.flatnonzero(g.grp[pi]==c);pj,pw=g.weights(g.X[pi[t]],ch.lo,ch.n,h);maps[c]=(s,j,w,t,pj,pw)
tiny=np.flatnonzero(~np.isin(vg[u],list(charts)));assert len(tiny)==0 or np.all(vg[u[tiny]]<7)
def split(x):return {c:ch.project(x.reshape(-1,3)[offset[i]:offset[i+1]])for i,(c,ch)in enumerate(charts.items())}
def flatten(D0):return np.concatenate(list(D0.values())).ravel()
def constraints(Y):
 W=Xw.copy();P0=g.X[pi].copy()
 for c,ch in charts.items():
  s,j,w,t,pj,pw=maps[c];W[s]=np.einsum('ij,ijk->ik',w,Y[c][j]);P0[t]=np.einsum('ij,ijk->ik',pw,Y[c][pj])
 vals=np.einsum('ijkd,id->ijk',W[pair],axis);i0=vals[:,0].argmax(1);i1=vals[:,1].argmin(1);k=np.arange(len(pair));gap=np.maximum(vals[k,0,i0]-vals[k,1,i1]+.02,0)
 d=np.maximum(pr-np.einsum('ij,ij->i',pn,P0),0)
 return gap,d,i0,i1
def metrics(Y):
 material=[mat.metrics(g.J(Y[c],ch.ia,ch.ib,h),ch.surf)for c,ch in charts.items()];gap,d,_,_=constraints(Y)
 return {'materialBad':sum(q['badTets']for q in material),'negativeDet':sum(q['negativeDetTets']for q in material),'materialSeverity':sum(q['sumViolationSquared']for q in material),'satWitnesses':len(gap),'satDeficits':int((gap>.02).sum()),'satMaxMm':float(gap.max()),'satSeverity':float(np.sum(gap*gap)),'bonePlanes':len(d),'boneDeficits':int((d>.02).sum()),'boneMaxMm':float(d.max()),'boneSeverity':float(np.sum(d*d)),'groups':material}
def run(weight,steps):
 reg=1e-4;cw=weight;bw=weight;t0=time.time();x=flatten({c:ch.Y0 for c,ch in charts.items()});initial=metrics(split(x));history=[{'it':0,**initial}];bestY=split(x);best=initial
 def score(q):return (q['negativeDet'],int(q['materialBad']>0),q['materialSeverity'] if q['materialBad'] else q['satSeverity']+q['boneSeverity'],q['satSeverity']+q['boneSeverity'])
 def obj(x):
  Y=split(x);res={c:ch.material(Y[c],reg)for c,ch in charts.items()};fun=sum(v[0]for v in res.values());G={c:v[1]for c,v in res.items()}
  gap,d,i0,i1=constraints(Y);fun+=(cw*np.dot(gap,gap)+bw*np.dot(d,d))/(h*h)
  k=np.arange(len(pair));v0=pair[k,0,i0];v1=pair[k,1,i1];grad=2*cw*gap[:,None]*axis/(h*h);Wgrad=np.stack([np.bincount(v0,weights=grad[:,j],minlength=len(u))-np.bincount(v1,weights=grad[:,j],minlength=len(u))for j in range(3)],1)
  pg=-2*bw*d[:,None]*pn/(h*h)
  for c,ch in charts.items():
   s,j,w,t,pj,pw=maps[c];G[c]+=ch.scatter(j,w,Wgrad[s])+ch.scatter(pj,pw,pg[t]);G[c]=ch.gradproject(G[c])
  return float(fun),flatten(G)
 it=0
 def cb(x0):
  nonlocal it,best,bestY
  it+=1
  if it%20==0:
   Y=split(x0);q=metrics(Y);history.append({'it':it,**q})
   if score(q)<score(best):best=q;bestY=Y
   print(weight,it,{k:v for k,v in q.items()if k!='groups'},flush=True)
 for stage in range(3):
  # Continue numerical optimization, never use this as an accepted start.
  # Decrease contact penalty for material feasibility if needed; tests unchanged.
  cw=bw=weight/(3**stage);reg=1e-4*(.2**stage)
  r=minimize(obj,x,jac=True,method='L-BFGS-B',callback=cb,options={'maxiter':steps,'maxls':30,'ftol':1e-12,'gtol':1e-7,'maxcor':10});x=r.x;Y=split(x);q=metrics(Y);history.append({'it':it,'stage':stage,**q})
  if score(q)<score(best):best=q;bestY=Y
  print('stage',stage,'sec',time.time()-t0,'best', {k:v for k,v in best.items()if k!='groups'},flush=True)
 label=f'{mode}-w{weight:g}';files=[];combined=g.X0.copy()
 for c,ch in charts.items():
  Y=bestY[c];index,w=g.weights(g.X[ch.ix],ch.lo,ch.n,h);pos=(np.einsum('ij,ijk->ik',w,Y[index])*g.S).astype('<f4');want=(ch.Ypin*g.S).astype('<f4');q0=pos[np.searchsorted(ch.ix,ch.pin)];assert np.array_equal(q0,want)
  combined[ch.ix]=pos
  fp=O/f'{label}-g{c}.npz';np.savez_compressed(fp,lo=ch.lo,n=ch.n,step=h,field=Y,sourceIndices=ch.ix,position=pos,retained=ch.occ,boundary=ch.surface);files.append({'group':c,'file':fp.name,'sha':g.H(fp.read_bytes()),'fieldSHA':g.H(Y.tobytes()),'pinF32Exact':True})
 combined.tofile(O/f'{label}.f32');rep={'scope':__doc__,'mode':mode,'angle':a,'weight':weight,'initial':initial,'best':best,'history':history,'files':files,'combinedSHA':g.H(combined.tobytes()),'seconds':time.time()-t0,'releaseReady':False};(O/f'{label}.json').write_text(json.dumps(rep,indent=2));print('DONE',label,rep['seconds'],flush=True)
if __name__=='__main__':run(float(sys.argv[1]),int(sys.argv[2]))
