"""Research-only per seam-connected material-group regular tetrahedral chart.
No source vertex, owner mask, original mesh topology or prior model is changed.
Separate charts remove only the unnecessary global across-disconnected-groups
ambient Lipschitz restriction. Original material singular/determinant gate
[.5,2] remains; no contact, exact partition, continuous or release claim.
ADMM is a heuristic, its failures are not infeasibility proofs."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,itertools,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'));D=Path('research/20261231-1000');O=Path('../grid1000');O.mkdir(exist_ok=True,parents=True)
H=lambda b:hashlib.sha256(b).hexdigest();S=.00555
def rd(k):
 r=M['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X0=rd('sourceFloat32');X=X0.astype(float)/S;F=rd('faces').astype(int);ids=rd('sourceIndex')[rd('pins')];owners=rd('owners')
labels0=np.load('research/20261229-2330/native-lat-source2330.npz');assert np.array_equal(labels0['F'],F);labels=labels0['labels'];grp=np.where(labels==9,0,labels)
rigPath=Path('research/20261231-0330/stock-broad-receipt0330.json.gz');rr=json.load(gzip.open(rigPath));assert rr['allPassed'] and not rr['failures'];rigs={p['angle']:p['meta']['bones']for p in rr['poses']}
def transform(v,g,b):
 if g==0:return v.copy()
 r=b['scapula' if g==1 else 'humerus'];return Rotation.from_quat(r['q']).apply(v-np.asarray(r['rest'])/S)+np.asarray(r['p'])/S
def grid(c,h):
 ix=np.flatnonzero(grp==c);p=X[ix];lo=np.floor(p.min(0)/h)*h-h;hi=np.ceil(p.max(0)/h)*h+h;n=np.rint((hi-lo)/h).astype(int)+1
 node=(np.indices(tuple(n)).reshape(3,-1).T*h+lo)
 return lo,n,node,ix
def weights(v,lo,n,h):
 t=(v-lo)/h;i=np.floor(t).astype(int);i=np.minimum(i,n-2);u=t-i;assert (i>=0).all()and(i<n-1).all()and(u>=-1e-10).all()and(u<=1+1e-10).all()
 o=np.argsort(-u,axis=1,kind='stable');z=np.take_along_axis(u,o,axis=1);w=np.c_[1-z[:,0],z[:,0]-z[:,1],z[:,1]-z[:,2],z[:,2]]
 i1=i.copy();i1[np.arange(len(i)),o[:,0]]+=1;i2=i1.copy();i2[np.arange(len(i)),o[:,1]]+=1
 ix=np.stack([i,i1,i2,i+1],1);j=np.ravel_multi_index(ix.transpose(2,0,1),tuple(n));assert (w>=-1e-10).all()
 return j,w
def locks(c,mode,h):
 lo,n,node,ix=grid(c,h);sel=(grp[ids]==c)&((owners!=1)if mode=='slide' else True);pin=ids[sel];po=owners[sel];j,w=weights(X[pin],lo,n,h)
 own=np.full(len(node),-1,int);conf=[]
 # Strong sufficient pin control: every nonzero-support tetra node prescribed
 # the corresponding rigid owner transform. A conflict is not intrinsic proof.
 for k,g in zip(j,po):
  for l in k:
   if own[l]>=0 and own[l]!=g:conf.append((int(l),int(own[l]),int(g)))
   own[l]=g
 return lo,n,node,ix,pin,po,own,conf
def tetra_edges(n):
 stride=np.array([n[1]*n[2],n[2],1]);C=np.indices(tuple(n-1)).reshape(3,-1).T;start=C@stride;F0=[];F1=[]
 for perm in itertools.permutations(range(3)):
  a=start.copy();i0=np.empty((len(a),3),int);i1=i0.copy()
  for ax in perm:
   i0[:,ax]=a;i1[:,ax]=a+stride[ax];a=a+stride[ax]
  F0.append(i0);F1.append(i1)
 return np.concatenate(F0),np.concatenate(F1)
def graph(ia,ib,N):
 a=ia.ravel();b=ib.ravel();K=coo_matrix((np.r_[np.ones(len(a)),np.ones(len(a)),-np.ones(len(a)),-np.ones(len(a))],(np.r_[a,b,a,b],np.r_[a,b,b,a])),shape=(N,N)).tocsc()
 return K
def J(Y,ia,ib,h):return ((Y[ib]-Y[ia])/h).transpose(0,2,1)
def metrics(A):
 s=np.linalg.svd(A,compute_uv=False);det=np.linalg.det(A);bad=(s[:,-1]<.5)|(s[:,0]>2)|(det<.5)|(det>2)
 return {'badTets':int(bad.sum()),'minSingular':float(s[:,-1].min()),'maxSingular':float(s[:,0].max()),'minDet':float(det.min()),'maxDet':float(det.max()),'singularBelow':int((s[:,-1]<.5).sum()),'singularAbove':int((s[:,0]>2).sum()),'volumeBelow':int((det<.5).sum()),'volumeAbove':int((det>2).sum())}
def project(A):
 u,s,v=np.linalg.svd(A,full_matrices=False);neg=np.linalg.det(u@v)<0;u[neg,:,-1]*=-1
 # Positive orientation, original band with modest interior target.
 # Log shift to satisfy determinant; not a global nearest projection.
 logs=np.log(np.clip(s,.515,1.985));L=np.log(.515);U=np.log(1.985);sum0=logs.sum(1);target=np.clip(sum0,L,U)
 todo=np.abs(sum0-target)>1e-13
 if todo.any():
  z=logs[todo];t=target[todo];a=np.full(len(z),-5.);b=np.full(len(z),5.)
  for i in range(15):
   m=(a+b)*.5;v0=np.clip(z+m[:,None],L,U).sum(1);a=np.where(v0<t,m,a);b=np.where(v0<t,b,m)
  logs[todo]=np.clip(z+((a+b)*.5)[:,None],L,U)
 return (u*np.exp(logs)[:,None,:])@v
def run(c,mode,angle,h,iters):
 t0=time.time();lo,n,node,ix,pin,po,own,conf=locks(c,mode,h);N=len(node);assert len(pin)>0
 info={'group':c,'mode':mode,'angle':angle,'stepMm':h,'nodes':N,'dims':n.tolist(),'sourceVertices':len(ix),'ownerPins':len(pin),'nodeOwners':{str(k):int((own==k).sum())for k in [0,1,2]},'conflicts':len(conf),'releaseReady':False}
 if conf:return {**info,'status':'overconstrained owner-cell support conflict','examples':conf[:10]}
 b=rigs[angle];known=np.flatnonzero(own>=0);free=np.flatnonzero(own<0);Y0=node.copy()
 for g in [0,1,2]:
  sl=own==g;Y0[sl]=transform(node[sl],g,b)
 ia,ib=tetra_edges(n);K=graph(ia,ib,N);a=ia.ravel();bb=ib.ravel();shape=(len(ia),3,3)
 # Harmonic displacement seed, no boundary identity clamp; owner nodes exact.
 fixY=Y0[known].copy();D0=Y0-node;mu=1e-5
 if len(free):
  L=K[free][:,free]+diags(np.full(len(free),mu));fac=splu(L.tocsc());D0[free]=fac.solve(-(K[free][:,known]@D0[known]));Y0=node+D0;Y0[known]=fixY
 else:fac=None
 Y=Y0.copy();dual=np.zeros(shape);base=metrics(J(Y,ia,ib,h));best=base;bestY=Y.copy();bestIt=0;history=[{'it':0,**base}]
 # no free-node fidelity except tiny numerical regularizer toward seed.
 for it in range(1,iters+1):
  A=J(Y,ia,ib,h)
  C=project(A+dual);target=(C-dual).transpose(0,2,1)*h;target=target.reshape(-1,3)
  rhs=np.stack([np.bincount(bb,weights=target[:,k],minlength=N)-np.bincount(a,weights=target[:,k],minlength=N)for k in range(3)],1)
  if len(free):Y[free]=fac.solve(rhs[free]-K[free][:,known]@fixY+mu*Y0[free])
  Y[known]=fixY
  A=J(Y,ia,ib,h);dual+=A-C
  if it%5==0 or it==iters:
   met=metrics(A);history.append({'it':it,'residualRms':float(np.sqrt(np.mean((A-C)**2))),**met})
   if met['badTets']<best['badTets'] or (met['badTets']==best['badTets'] and met['minDet']>best['minDet']):best=met;bestY=Y.copy();bestIt=it
   if not met['badTets']:break
 j,w=weights(X[ix],lo,n,h);V=np.einsum('ij,ijk->ik',w,bestY[j]);pos=(V*S).astype('<f4')
 I=np.searchsorted(ix,pin);want=X0[pin].copy()
 for g in [0,1,2]:
  sl=po==g;want[sl]=(transform(X[pin[sl]],g,b)*S).astype('<f4')
 # exact F32 encoding of actual rigid owner positions.
 err=np.linalg.norm(V[I]-np.vstack([transform(X[pin[k:k+1]],int(po[k]),b)[0]for k in range(len(pin))]),axis=1)
 fixedExact=np.array_equal(pos[I],want);mask=(grp[F[:,0]]==c);ff=np.searchsorted(ix,F[mask]);src=X[F[mask]];dst=pos.astype(float)[ff]/S
 norm=lambda v:np.linalg.norm(v,axis=-1)
 er=norm(dst-dst[:,[1,2,0]])/norm(src-src[:,[1,2,0]]);ar=norm(np.cross(dst[:,1]-dst[:,0],dst[:,2]-dst[:,0]))/norm(np.cross(src[:,1]-src[:,0],src[:,2]-src[:,0]))
 q={**info,'status':'diagnostic','tets':len(ia),'initial':base,'best':best,'bestIt':bestIt,'history':history,'originalPinFloat32Exact':fixedExact,'maxPinErrMm':float(err.max(initial=0)),'sourceChordEdgeFail':int(((er<.5)|(er>2)).sum()),'sourceChordAreaFail':int(((ar<.5)|(ar>2)).sum()),'sourceChordMinEdge':float(er.min()),'sourceChordMaxEdge':float(er.max()),'sourceChordMinArea':float(ar.min()),'sourceChordMaxArea':float(ar.max()),'positionSHA':H(pos.tobytes()),'fieldSHA':H(bestY.tobytes()),'seconds':time.time()-t0}
 name=f'g{c}-{mode}-a{angle}-h{h:g}';np.savez_compressed(O/f'{name}.npz',lo=lo,n=n,step=h,field=bestY,sourceIndices=ix,position=pos,nodeOwners=own);(O/f'{name}.json').write_text(json.dumps(q,indent=2));return q
if __name__=='__main__':
 if sys.argv[1]=='scan':
  out=[]
  for c in [0,7,8]:
   for mode in ['fixed','slide']:
    for h in [16.,12.,8.,6.,4.]:
     _,n,node,ix,pin,po,own,conf=locks(c,mode,h);row={'group':c,'mode':mode,'stepMm':h,'nodes':len(node),'dims':n.tolist(),'sourceVertices':len(ix),'pins':len(pin),'conflicts':len(conf),'owners':{str(k):int((own==k).sum())for k in [0,1,2]}};out.append(row);print(row,flush=True)
  (O/'scan.json').write_text(json.dumps({'scope':__doc__,'rows':out},indent=2))
 else:
  q=run(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),float(sys.argv[4]),int(sys.argv[5]));print({k:v for k,v in q.items() if k!='history'},flush=True)
