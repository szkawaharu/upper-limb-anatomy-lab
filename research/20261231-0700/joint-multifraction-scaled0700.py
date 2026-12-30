"""Common source-ID scalar correction of transported 135-degree patch.
Preserves fixed pins and all measured angle shape guard with exact Float32
outputs; contact/actual rendering/volume and inter-angle tests separate."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys
from scipy.spatial.transform import Rotation
from scipy.sparse import csr_matrix,vstack,eye,hstack
from scipy.optimize import linprog
R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0700/results');D=Path('work0330');S=.00555;N=lambda v:np.linalg.norm(v,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
k='v60DeltMid';X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4').astype(float);pin=(w==0)|(w==1);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))
stockq=np.fromfile(R.parent/f'{k}-135.f32','<f4').reshape(-1,3);target=np.fromfile(O/f'{k}-guarded-render-135.f32','<f4').reshape(-1,3);delta=(target.astype(float)-stockq.astype(float))/S;active=np.flatnonzero(N(delta)>0);assert not np.any(pin[active]);n=len(active);ix=np.full(len(X),-1,int);ix[active]=np.arange(n);ei=np.flatnonzero((ix[E]>=0).any(1));fi=np.flatnonzero((ix[F]>=0).any(1));EE=E[ei];FF=F[fi];l0=L[ei];a0=A[fi];vis=np.array(json.load(open('work0600/results/deltoid-stock-and-raw0600.json'))['visibleBadSourceIDs'],int);vix=np.flatnonzero(np.isin(fi,vis))
rig=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'))
def blend(a):
 b=next(x['bones']for x in rig['stockFrames']if x['angle']==a and x['yaw']==315);qa=np.array(b['scapula']['q']);qb=np.array(b['humerus']['q'])
 if qa@qb<0:qb=-qb
 q=qa*(1-w[:,None])+qb*w[:,None];q/=N(q)[:,None];return Rotation.from_quat(q)
local=blend(135).inv().apply(delta);mode=sys.argv[1];tag=sys.argv[2];seedfiles=sys.argv[3:];baseangles=(30,60,90,135,171);angles=tuple((a,f)for a in baseangles for f in ([1.] if a in (30,60) else [.25,.5,.75,1.]))
def smooth(t):t=np.clip(t,0,1);return t*t*t*(10+t*(-15+6*t))
def amplitude(a):return float(smooth(a/135) if mode=='gradual' else smooth((a-60)/75)*smooth((180-a)/45))
q0={};vel={}
for a in angles:
 aa,lam=a;root=R.parent if aa>=135 else Path('/tmp/stock-trap0330');Q=np.fromfile(root/f'{k}-{aa}.f32','<f4').reshape(-1,3);q0[a]=Q.astype(float)/S;vel[a]=lam*amplitude(aa)*blend(aa).apply(local);vel[a][pin]=0
def geom(V,a,deriv=False):
 d=V[EE[:,1]]-V[EE[:,0]];ln=N(d);er=ln/l0;T=V[FF];u=T[:,1]-T[:,0];v=T[:,2]-T[:,0];cr=np.cross(u,v);an=N(cr);ar=an/a0
 if not deriv:return np.r_[er,ar]
 eg=d/ln[:,None]/l0[:,None];nn=cr/an[:,None];g1=np.cross(v,nn)/a0[:,None];g2=np.cross(nn,u)/a0[:,None]
 def jac(verts,g):
  vv=np.sum(vel[a][verts]*g,2);cc=ix[verts].ravel();rr=np.repeat(np.arange(len(verts)),verts.shape[1]);z=vv.ravel();ok=(cc>=0)&(z!=0)
  return csr_matrix((z[ok],(rr[ok],cc[ok])),shape=(len(verts),n))
 J=vstack([jac(EE,np.stack([-eg,eg],1)),jac(FF,np.stack([-g1-g2,g1,g2],1))],format='csr')
 return np.r_[er,ar],J
def pose(alpha,a):
 q=q0[a].copy();q[active]+=vel[a][active]*alpha[:,None];return (q*S).astype('<f4').astype(float)/S
ref={a:geom(q0[a],a)for a in angles};low={a:np.minimum(.5,g)for a,g in ref.items()};high={a:np.maximum(2,g)for a,g in ref.items()};bad0={a:(g<.5)|(g>2)for a,g in ref.items()}
def check(alpha):
 out=[];viol={};bad=0
 for a in angles:
  v=pose(alpha,a);g=geom(v,a);dev=np.maximum(low[a]-g,0)+np.maximum(g-high[a],0);new=(((g<.5)|(g>2))&~bad0[a]);ix0=np.flatnonzero((dev>1e-5)|new);viol[a]=ix0;bad+=len(ix0);out.append({'angle':a[0],'fraction':a[1],'newShape':int(new.sum()),'worseShape':int((dev>1e-5).sum()),'maxWorse':float(dev.max(initial=0)),'patchBad':int(((g<.5)|(g>2)).sum()),'basePatchBad':int(bad0[a].sum()),'maxMoveMm':float(N(v-q0[a]).max()),'visibleDeficit':float((np.maximum(.5-g[len(EE)+vix],0)+np.maximum(g[len(EE)+vix]-2,0)).sum())})
 return bad,out,viol
# Keep alpha coherent over the actual surface graph. Only vertices with a
# previously accepted correction have variables; fixed neighbors anchor zero.
rr=[];cc=[];vv=[]
for j,(u,v)in enumerate(EE):
 for i,s in [(u,1),(v,-1)]:
  if ix[i]>=0:rr.append(j);cc.append(ix[i]);vv.append(s)
DG=csr_matrix((vv,(rr,cc)),shape=(len(EE),n));dnum=DG.shape[0];I=eye(dnum,format='csr');weight=np.clip(N(delta[active])/.01,.1,5);alpha=np.zeros(n);best=0;hist=[];lock=set(int(x)for fn in seedfiles for x in json.load(open(O/fn))['lockedVertexIDs']);cuts={a:set()for a in angles};stale=0
for it in range(15):
 M=[];rhs=[];trust=.35
 for a in angles:
  V=pose(alpha,a);g,J=geom(V,a,True);G=vstack([J,-J]);v=np.r_[g-low[a],high[a]-g];rn=np.asarray(abs(G).sum(1)).ravel();m=(rn>0)&(v<rn*trust+.01);v=np.maximum(v,0);v-=np.minimum(v,.0001)
  if cuts[a]:ii=np.array(list(cuts[a]),int);m[ii]=rn[ii]>0
  M.append(-G[m]);rhs.append(v[m])
 G=vstack(M,format='csr');b=np.concatenate(rhs);mat=vstack([hstack([G,csr_matrix((G.shape[0],dnum))]),hstack([DG,-I]),hstack([-DG,-I])],format='csr');br=np.r_[b,-DG@alpha,DG@alpha];obj=np.r_[-weight,np.full(dnum,.04)]
 bounds=[(0,0)if u in lock else (-min(trust,alpha[i]),min(trust,1-alpha[i]))for i,u in enumerate(active)]+[(0,None)]*dnum
 z0=np.r_[np.zeros(n),np.abs(DG@alpha)]
 norm=np.maximum(1.,np.maximum(np.asarray(abs(mat).max(axis=1).toarray()).ravel(),np.abs(br)));mat=mat.multiply(1/norm[:,None]).tocsr();br=br/norm
 zres=float(np.max(mat@z0-br));print('zero feasible residual',zres,'rows',mat.shape[0],flush=True)
 sol=linprog(obj,A_ub=mat,b_ub=br,bounds=bounds,method='highs-ipm',options={'time_limit':45,'presolve':False,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
 print('LP',it,len(lock),sol.success,sol.message,flush=True)
 if not sol.success:break
 accepted=False
 for step in (1,.5,.25,.125,.0625,.03125):
  t=alpha+step*sol.x[:n];q,rows,vio=check(t);value=float(weight@t)
  if q==0 and value>best+1e-6:
   alpha=t;best=value;hist.append({'it':it,'step':step,'value':value,'rows':rows});print('ACCEPT',it,step,best,rows,flush=True);accepted=True;break
  if q and step<=.125:
   for a,ids in vio.items():
    for i in ids:
     verts=EE[i]if i<len(EE)else FF[i-len(EE)]
     lock.update(int(x)for x in verts if ix[x]>=0)
  if q:
   for a,ids in vio.items():
    g=geom(pose(t,a),a);cuts[a].update(map(int,ids[g[ids]<low[a][ids]]));cuts[a].update(map(int,len(g)+ids[g[ids]>high[a][ids]]))
  print('REJECT',it,step,q,value,flush=True)
 if not accepted:
  stale+=1
  if stale>=6:break
 else:stale=0
 if best>0:
  for a in angles:
   if a[1]!=1:continue
   P=(pose(alpha,a)*S).astype('<f4');assert np.array_equal(P[pin],(q0[a]*S).astype('<f4')[pin]);P.tofile(O/f'{k}-{tag}-{a[0]}.f32')
  j={'scope':__doc__,'mode':mode,'activeIDs':active.tolist(),'alpha':alpha.tolist(),'history':hist,'locked':sorted(lock),'final':check(alpha)[1],'weightedAlpha':best,'weightedMax':float(weight.sum()),'releaseReady':False};(O/f'patch-{tag}0700.json').write_text(json.dumps(j,indent=2))
print('FINAL',mode,best,'max',float(weight.sum()),check(alpha)[1],flush=True)
if best==0:(O/f'patch-{tag}0700.json').write_text(json.dumps({'scope':__doc__,'mode':mode,'history':hist,'locked':sorted(lock),'final':check(alpha)[1],'weightedAlpha':best,'weightedMax':float(weight.sum()),'releaseReady':False},indent=2))
