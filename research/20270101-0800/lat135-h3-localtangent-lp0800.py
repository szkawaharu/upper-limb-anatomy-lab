"""Research-only tangent linear feasibility and L1 correction seed for
the accepted nested H3 group0 artificial stage. Keep exact original
pin equations and unchanged material/positive-local-monotone bounds;
linear constraints are not a proof until the new nonlinear and exact
checks pass. Do not save a failed trial geometry."""
from pathlib import Path
import numpy as np,json,hashlib,sys,os,time
from scipy.sparse import coo_matrix,hstack,eye,csr_matrix
from scipy.optimize import linprog
H=lambda b:hashlib.sha256(b).hexdigest();G=Path('../grid0700');R=Path('research/20270101-0800')
src=(R/'lat135-g0-nested-active0800.py').read_text();src=src[:src.index('initial=metrics(prev,t)')];ns={'__name__':'tangent','__file__':str(R/'lat135-h3-tangent-lp0800.py')};exec(compile(src,'nested-original-setup','exec'),ns)
z=np.load(G/'lat135-g0-nested-active0800-scaffold.npz');q=json.load(open(G/'lat135-g0-nested-active0800-scaffold.json'));assert H((G/'lat135-g0-nested-active0800-scaffold.npz').read_bytes())==q['fileSHA'] and np.array_equal(z['activeNodes'],ns['I']);Y=z['activeField'];t=q['fraction'];assert ns['good'](ns['metrics'](Y,t))
g=ns['g'];ia=ns['ia'];ib=ns['ib'];h=ns['h'];surf=ns['surf'];V=ns['V'];support=ns['support'];N=ns['N'];d,_=ns['target'](1);seed=ns['project'](Y+ns['lift'](d-V@Y[support]),d)
A=g.J(Y,ia,ib,h);U,S,W=np.linalg.svd(A,full_matrices=False);dt=np.linalg.det(A);amin=S[:,1]*S[:,2];amax=S[:,0]*S[:,1];B=ns['Rd'](1).T@A;ev,EE=np.linalg.eigh(.5*(B+B.transpose(0,2,1)))
# Material constraint derivatives at verified accepted source geometry.
# Use all constraints within .07 of their unchanged limits, plus all
# constraints in any tetra failed by the current lifted (unaccepted) trial.
T=g.J(seed,ia,ib,h);st=np.linalg.svd(T,compute_uv=False);tt=np.linalg.det(T);ta=st[:,1]*st[:,2];tb=st[:,0]*st[:,1]
seedbad=(st[:,-1]<.5)|(st[:,0]>2)|(tt<.5)|(tt>2)|(surf&((ta<.5)|(tb>2)))
varNodes=np.unique(np.r_[ia[seedbad].ravel(),ib[seedbad].ravel()]);ring=np.isin(ia,varNodes).any(1)|np.isin(ib,varNodes).any(1);varNodes=np.unique(np.r_[ia[ring].ravel(),ib[ring].ravel()]);affected=np.isin(ia,varNodes).any(1)|np.isin(ib,varNodes).any(1);choices=[]
def addselect(vals,grad,kind,sign,limit,where):
 idx=np.flatnonzero(where&affected);choices.append((idx,grad[idx]*sign,(limit-sign*vals[idx]),kind))
C=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2)
outer=lambda k:U[:,:,k,None]*W[:,None,k,:]
a0=outer(0);a1=outer(1);a2=outer(2);m0=S[:,2,None,None]*a1+S[:,1,None,None]*a2;M0=S[:,1,None,None]*a0+S[:,0,None,None]*a1
# More interior than actual thresholds; if the linearized target is feasible,
# independent nonlinear full material test still decides.
for vals,grad,kind,sg,lim,near in [
 (S[:,0],a0,'singular_max',1,1.998,S[:,0]>1.93),
 (S[:,2],a2,'singular_min',-1,-.502,S[:,2]<.57),
 (dt,C,'det_max',1,1.998,dt>1.93),(dt,C,'det_min',-1,-.502,dt<.57),
 (amax,M0,'area_max',1,1.998,surf&(amax>1.93)),(amin,m0,'area_min',-1,-.502,surf&(amin<.57))]:
 addselect(vals,grad,kind,sg,lim,near|(seedbad if not kind.startswith('area')else seedbad&surf))
u=EE[:,:,0];grad=ns['Rd'](1)@np.einsum('ij,ik->ijk',u,u);addselect(ev[:,0],grad,'local_mono',-1,-.014,ev[:,0]<.06)
selected=np.unique(np.concatenate([x[0]for x in choices]));ids=varNodes;print('LOCAL TANGENT constraints',[(x[3],len(x[0]))for x in choices],'critical tets',len(selected),'active correction nodes',len(ids),'seed bad',int(seedbad.sum()),flush=True)
delta0=seed-Y;K=3*len(ids);rr=[];cc=[];vv=[];rhs=[];row=0
for idx,gg,b,kind in choices:
 for k,j in enumerate(idx):
  v=gg[k].T/h;ii=ia[j];jj=ib[j];base=0.
  for col in range(3):
   for node,sg in [(ii[col],-1),(jj[col],1)]:
    base+=sg*float(v[col]@delta0[node]);ni=int(np.searchsorted(ids,node))
    if ni==len(ids) or ids[ni]!=node:continue
    for dim in range(3):rr.append(row);cc.append(3*ni+dim);vv.append(sg*v[col,dim])
  rhs.append(b[k]-base);row+=1
Aub=coo_matrix((vv,(rr,cc)),shape=(row,K)).tocsr();rhs=np.array(rhs);rr=[];cc=[];vv=[]
for k in range(3):
 for i in range(len(V)):
  ind=np.flatnonzero(abs(V[i])>1e-14)
  for a in ind:
   node=support[a];idx=int(np.searchsorted(ids,node))
   if idx<len(ids) and ids[idx]==node:rr.append(k*len(V)+i);cc.append(3*idx+k);vv.append(V[i,a])
E=coo_matrix((vv,(rr,cc)),shape=(3*len(V),K)).tocsr();E=E[np.diff(E.indptr)>0];rhs2=np.zeros(E.shape[0])
Id=eye(K,format='csr');S0=csr_matrix(Aub.shape);Aub2=__import__('scipy.sparse').sparse.vstack([hstack([Aub,S0]),hstack([Id,-Id]),hstack([-Id,-Id])]).tocsr();BR=np.r_[rhs,np.zeros(2*K)]
EE=hstack([E,csr_matrix((E.shape[0],K))]).tocsr();lim=3.
res=linprog(np.r_[np.zeros(K),np.ones(K)],A_ub=Aub2,b_ub=BR,A_eq=EE,b_eq=rhs2,bounds=[(-lim,lim)]*K+[(0,None)]*K,method='highs',options={'time_limit':160})
out=dict(scope=__doc__,acceptedSeedSHA=q['fileSHA'],acceptedFraction=t,selectedTets=len(selected),nodes=len(ids),constraintRows=Aub.shape[0],seedBadTets=int(seedbad.sum()),solverStatus=int(res.status),solverMessage=str(res.message),releaseReady=False)
if res.success:
 v=delta0.copy();v[ids]+=res.x[:K].reshape(-1,3);Z=ns['project'](Y+v,d);met=ns['metrics'](Z,1);out['actualNonlinearMetrics']=met;out['allPassed']=bool(ns['good'](met));print('TANGENT nonlinear',met,flush=True)
 if ns['good'](met):
  # This is accepted *numerical endpoint only*. Store the same illustrative
  # active-field format, and build exact full chart for independent QA.
  tag='lat135-g0-nested-localtangent0800';p=G/(tag+'-scaffold.npz');np.savez_compressed(p,lo=ns['lo'],n=ns['n'],activeNodes=ns['I'],activeField=Z,sourceIndices=ns['ix']);p.with_suffix('.json').write_text(json.dumps(dict(scope=__doc__,fraction=1,seedFileSHA=q['seedFileSHA'],fieldSHA=H(Z.tobytes()),fileSHA=H(p.read_bytes()),metrics=met,sourceGroups=list(range(7)),lastStep=1-t,history=[out],occupancy=ns['proof'],releaseReady=False),indent=2))
  J,W=ns['g'].weights(ns['node'],ns['lo'],ns['cn'],6.);full=np.einsum('ij,ijk->ik',W,ns['c0']['field'][J]);full[ns['I']]=Z;j,w=ns['g'].weights(ns['g'].X[ns['ix']],ns['lo'],ns['n'],3.);pos=(np.einsum('ij,ijk->ik',w,full[j])*g.S).astype('<f4');_,des=ns['target'](1);assert np.array_equal(pos[np.searchsorted(ns['ix'],ns['pin'])],(des*g.S).astype('<f4'))
  p=G/(tag+'.npz');np.savez_compressed(p,lo=ns['lo'],n=ns['n'],step=3.,field=full,sourceIndices=ns['ix'],position=pos,retained=ns['occ'],boundary=ns['bound'],referenceRotation=ns['Rd'](1));p.with_suffix('.json').write_text(json.dumps(dict(scope=__doc__,group=0,sourceGroups=list(range(7)),mode='fixed',angle=135,reached=1,fileSHA=H(p.read_bytes()),fieldSHA=H(full.tobytes()),positionSHA=H(pos.tobytes()),ambientGlobalMonotoneCertified=False,releaseReady=False),indent=2))
(R/'lat135-h3-localtangent-lp0800.json').write_text(json.dumps(out,indent=2));print(out,flush=True)
