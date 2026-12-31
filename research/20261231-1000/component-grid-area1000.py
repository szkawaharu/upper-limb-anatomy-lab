"""Per-group tetra chart with barycentric equality and all-plane area constraints at original owner vertices.
Strong owner-cell-node locking is not required. Numerical factorization
preserves exact F32 owner encodings in checked candidates; no claim of exact
real arithmetic constraints until source-conforming verification. This is a
heuristic material diagnostic, never a release."""
from pathlib import Path
import importlib.util,numpy as np,json,sys,itertools,time
from scipy.sparse import diags
from scipy.sparse.linalg import splu
from scipy.linalg import cho_factor,cho_solve
spec=importlib.util.spec_from_file_location('base',Path(__file__).with_name('component-grid1000.py'));g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
O=g.O
# Conservative all-plane area gate: product of any pair of singular values
# within [.5,2] implies that bound for every infinitesimal tangent plane.
# Material determinant/singular bounds and actual discrete source checks remain.
def met(A):
 sv=np.linalg.svd(A,compute_uv=False);det=np.linalg.det(A);amin=sv[:,1]*sv[:,2];amax=sv[:,0]*sv[:,1];bad=(sv[:,-1]<.5)|(sv[:,0]>2)|(det<.5)|(det>2)|(amin<.5)|(amax>2)
 return {'badTets':int(bad.sum()),'minSingular':float(sv[:,-1].min()),'maxSingular':float(sv[:,0].max()),'minDet':float(det.min()),'maxDet':float(det.max()),'minPlaneArea':float(amin.min()),'maxPlaneArea':float(amax.max()),'singularBelow':int((sv[:,-1]<.5).sum()),'singularAbove':int((sv[:,0]>2).sum()),'volumeBelow':int((det<.5).sum()),'volumeAbove':int((det>2).sum()),'planeAreaBelow':int((amin<.5).sum()),'planeAreaAbove':int((amax>2).sum())}
def proj(A):
 u,s,v=np.linalg.svd(A,full_matrices=False);neg=np.linalg.det(u@v)<0;u[neg,:,-1]*=-1
 L=np.log(.515);U=np.log(1.985);z=np.log(np.clip(s,.515,1.985))
 sets=[(0,),(1,),(2,),(0,1),(0,2),(1,2),(0,1,2)]
 # cyclic slab projection, followed by guaranteed contraction toward zero.
 for _ in range(7):
  for ids in sets:
   w=z[:,ids].sum(1);d=(np.clip(w,L,U)-w)/len(ids);z[:,ids]+=d[:,None]
 factor=np.ones(len(z))
 for ids in sets:
  w=z[:,ids].sum(1);a=np.ones_like(w);np.divide(U,w,out=a,where=w>U);b=np.ones_like(w);np.divide(L,w,out=b,where=w<L);factor=np.minimum(factor,np.minimum(a,b))
 z*=factor[:,None]
 return (u*np.exp(z)[:,None,:])@v
g.metrics=met;g.project=proj

def grid(c,h,phase):
 ix=np.flatnonzero(g.grp==c);p=g.X[ix];ph=np.array(phase)*h/2
 lo=np.floor((p.min(0)-ph)/h)*h+ph-h;hi=np.ceil((p.max(0)-ph)/h)*h+ph+h;n=np.rint((hi-lo)/h).astype(int)+1
 return lo,n,np.indices(tuple(n)).reshape(3,-1).T*h+lo,ix
def constraint(c,m,h,phase,a):
 lo,n,node,ix=grid(c,h,phase);sel=(g.grp[g.ids]==c)&((g.owners!=1)if m=='slide'else True);pin=g.ids[sel];po=g.owners[sel];idx,w=g.weights(g.X[pin],lo,n,h)
 support=np.unique(idx[w>1e-14]);B=np.zeros((len(pin),len(support)));# zero/roundoff weights are omitted only below 1e-14; independently check pin error.
 for row in range(len(pin)):
  for i,v in zip(idx[row],w[row]):
   if v>1e-14:B[row,np.searchsorted(support,i)]+=v
 A=np.empty((len(pin),3));forbidden=False
 for k in [0,1,2]:A[po==k]=g.transform(g.X[pin[po==k]],k,g.rigs[a])
 u,s,v=np.linalg.svd(B,full_matrices=False);rank=int((s>s[0]*1e-11).sum());V=v[:rank];d=(u[:,:rank].T@A)/s[:rank,None];err=float(np.max(np.abs(B@(V.T@d)-A)))
 uniq=np.sum(V*V,axis=0)>1-1e-10;source=node[support[uniq]];target=(V.T@d)[uniq]
 if len(source)>1:
  i,j=np.triu_indices(len(source),1);rat=np.linalg.norm(target[i]-target[j],axis=1)/np.linalg.norm(source[i]-source[j],axis=1);ratmin=float(rat.min());ratmax=float(rat.max())
 else:ratmin=ratmax=1.
 return lo,n,node,ix,pin,po,support,V,d,{'nodes':len(node),'pinCount':len(pin),'supportNodes':len(support),'rank':rank,'targetResidualMm':err,'mandatoryNodeCount':int(uniq.sum()),'mandatoryMinRatio':ratmin,'mandatoryMaxRatio':ratmax}
def run(c,m,h,phase,a,iters):
 t0=time.time();lo,n,node,ix,pin,po,support,V,d,info=constraint(c,m,h,phase,a);N=len(node)
 meta={**info,'group':c,'mode':m,'angle':a,'stepMm':h,'phase':phase,'releaseReady':False};name=f'area-g{c}-{m}-a{a}-h{h:g}-p{"".join(map(str,phase))}'
 if info['targetResidualMm']>5e-8:return {**meta,'status':'inconsistent numerical pin equations for this basis'}
 ia,ib=g.tetra_edges(n);K=g.graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();mu=1e-5;fac=splu(K+diags(np.full(N,mu)))
 Ct=np.zeros((N,len(V)));Ct[support]=V.T;P0=fac.solve(Ct);Sch=V@P0[support];ch=cho_factor((Sch+Sch.T)*.5)
 def solve(rhs,target):
  z=fac.solve(rhs);z+=P0@cho_solve(ch,target-V@z[support]);return z
 # Best global rigid fit for the seed, followed by exact constrained harmonic residual.
 b0=g.rigs[a];Xpin=g.X[pin];Ypin=np.empty_like(Xpin)
 for k in [0,1,2]:Ypin[po==k]=g.transform(Xpin[po==k],k,b0)
 x0=Xpin.mean(0);y0=Ypin.mean(0);u,s0,v=np.linalg.svd((Xpin-x0).T@(Ypin-y0));T=v.T@u.T
 if np.linalg.det(T)<0:v[-1]*=-1;T=v.T@u.T
 ref=(node-x0)@T.T+y0
 if len(np.unique(po))==1:ref=g.transform(node,int(po[0]),b0)
 Y0=ref+solve(np.zeros_like(node),d-V@ref[support]);Y=Y0.copy();D=np.zeros((len(ia),3,3));base=g.metrics(g.J(Y,ia,ib,h));best=base;bestY=Y.copy();bestIt=0;history=[{'it':0,**base}]
 for it in range(1,iters+1):
  A=g.J(Y,ia,ib,h);C=g.project(A+D);target=(C-D).transpose(0,2,1).reshape(-1,3)*h
  rhs=np.stack([np.bincount(bb,weights=target[:,k],minlength=N)-np.bincount(aa,weights=target[:,k],minlength=N)for k in range(3)],1)
  Y=solve(rhs+mu*Y0,d);A=g.J(Y,ia,ib,h);D+=A-C
  if it%5==0 or it==iters:
   met=g.metrics(A);history.append({'it':it,'residualRms':float(np.sqrt(np.mean((A-C)**2))),**met})
   if met['badTets']<best['badTets'] or(met['badTets']==best['badTets']and met['minDet']>best['minDet']):best=met;bestY=Y.copy();bestIt=it
   if not met['badTets']:break
 j,w=g.weights(g.X[ix],lo,n,h);V0=np.einsum('ij,ijk->ik',w,bestY[j]);pos=(V0*g.S).astype('<f4');I=np.searchsorted(ix,pin);want=g.X0[pin].copy();W=np.empty((len(pin),3))
 for k in [0,1,2]:
  sl=po==k;W[sl]=g.transform(g.X[pin[sl]],k,g.rigs[a]);want[sl]=(W[sl]*g.S).astype('<f4')
 err=np.linalg.norm(V0[I]-W,axis=1);exact=np.array_equal(pos[I],want);mask=(g.grp[g.F[:,0]]==c);F=np.searchsorted(ix,g.F[mask]);src=g.X[g.F[mask]];dst=pos.astype(float)[F]/g.S
 norm=lambda x:np.linalg.norm(x,axis=-1)
 er=norm(dst-dst[:,[1,2,0]])/norm(src-src[:,[1,2,0]]);ar=norm(np.cross(dst[:,1]-dst[:,0],dst[:,2]-dst[:,0]))/norm(np.cross(src[:,1]-src[:,0],src[:,2]-src[:,0]))
 q={**meta,'status':'diagnostic','tets':len(ia),'initial':base,'best':best,'bestIt':bestIt,'history':history,'originalPinFloat32Exact':bool(exact),'maxPinErrMm':float(err.max()),'pinEncodingMismatches':int(np.any(pos[I]!=want,axis=1).sum()),'sourceChordEdgeFail':int(((er<.5)|(er>2)).sum()),'sourceChordAreaFail':int(((ar<.5)|(ar>2)).sum()),'sourceChordMinEdge':float(er.min()),'sourceChordMaxEdge':float(er.max()),'positionSHA':g.H(pos.tobytes()),'fieldSHA':g.H(bestY.tobytes()),'seconds':time.time()-t0}
 np.savez_compressed(O/f'{name}.npz',lo=lo,n=n,step=h,field=bestY,sourceIndices=ix,position=pos);(O/f'{name}.json').write_text(json.dumps(q,indent=2));return q
if __name__=='__main__':
 if sys.argv[1]=='scan':
  rows=[]
  for c in [0,7,8]:
   for m in ['fixed','slide']:
    if c==0 and m=='slide':continue
    for h in [16.,12.,8.,6.]:
     for ph in itertools.product([0,1],repeat=3):
      info=constraint(c,m,h,ph,171)[-1];x={**info,'group':c,'mode':m,'h':h,'phase':ph};rows.append(x)
  (O/'pin-scan171.json').write_text(json.dumps({'scope':__doc__,'rows':rows},indent=2))
  for c in [0,7,8]:
   for m in ['fixed','slide']:
    z=[x for x in rows if x['group']==c and x['mode']==m and x['targetResidualMm']<5e-8 and x['mandatoryMinRatio']>=.5-1e-8]
    print(c,m,sorted(z,key=lambda x:(x['mandatoryMaxRatio']>2,x['nodes'],x['mandatoryMaxRatio']))[:2],flush=True)
 else:
  q=run(int(sys.argv[1]),sys.argv[2],float(sys.argv[3]),tuple(map(int,sys.argv[4])),int(sys.argv[5]),int(sys.argv[6]));print({k:v for k,v in q.items()if k!='history'},flush=True)
