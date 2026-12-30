"""Shared four-muscle analytic slab refinement via common compact divergence-free local
translation curls. All fixed owner vertices stay outside support. Internal
numerical projection iterations are not accepted poses, no clinical claim."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from scipy.optimize import linprog
from scipy.spatial import cKDTree
from scipy.sparse import csr_matrix,coo_matrix,eye,hstack,vstack
D=Path('work0330');R=Path('/tmp/stock-trap0330/reference');O=Path('work0400/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();rr=float(sys.argv[1]);angle=int(sys.argv[2]);base=sys.argv[3];keys=('v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower')
xs=[];qs=[];cs=[];fs=[];regions=[];start=0
for k in keys:
 x=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;q=np.fromfile(O/f'{k}-{base}-{angle}.f32','<f4').reshape(-1,3).astype(float)/S;f=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4');c=((w==0)|(w==1)).astype('u1');xs.append(x);qs.append(q);fs.append(f+start);cs.append(c);regions.append(slice(start,start+len(x)));start+=len(x)
X=np.concatenate(xs);Q=np.concatenate(qs);C=np.concatenate(cs);F=np.concatenate(fs);N=lambda v:np.linalg.norm(v,axis=-1);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);area=lambda t:np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);ar0=N(area(X[F]));allMetrics=lambda V:(N(V[E[:,1]]-V[E[:,0]])/le,N(area(V[F]))/ar0)
e,a=allMetrics(Q);badE=(e<.5)|(e>2);badA=(a<.5)|(a>2);centers=np.unique(np.r_[E[badE].ravel(),F[badA].ravel()]);assert (C[centers]==0).all();dist=cKDTree(Q[C!=0]).query(Q[centers])[0];rad=np.minimum(rr,dist*.6);assert (rad>.05).all()
# Translation curls centered at uncorrected field points; supports cannot reach pins.
center=Q[centers].copy();near=cKDTree(center);active=np.array(sorted(set(j for c,r in zip(center,rad)for j in cKDTree(Q).query_ball_point(c,r+0.5))),int) # conservative affected set plus .5mm guard
assert not (C[active]!=0).any() if rr<dist.min()-.5 else True
active=active[C[active]==0];ix=np.full(len(X),-1,int);ix[active]=np.arange(len(active));ee=E[(ix[E]>=0).any(1)];ef=np.flatnonzero((ix[E]>=0).any(1));ff=F[(ix[F]>=0).any(1)];fi=np.flatnonzero((ix[F]>=0).any(1));le0=le[ef];ar00=ar0[fi];n=3*len(centers);print('PATCH',rr,'centers',len(centers),'active',len(active),'edges',len(ee),'faces',len(ff),'minPinDistance',float(dist.min()),flush=True)
def weights(V,k):
 r=V-center[k];L=N(r);# flat radius .15R, support R
 inner=.15*rad[k];u=np.clip((L-inner)/(rad[k]-inner),0,1);w=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(rad[k]-inner);g=np.divide(r,L[:,None],out=np.zeros_like(r),where=L[:,None]>0)*dw[:,None]
 return (w+ .5*np.sum(g*r,1))[:,None,None]*np.eye(3)[None]-.5*r[:,:,None]*g[:,None,:]
def basis(V):
 a=V[active];A=np.concatenate([weights(a,k)for k in range(len(center))],axis=2).reshape(-1,n);return csr_matrix(A)
def jac(verts,grad):
 rr=np.repeat(np.arange(len(verts)),verts.shape[1]*3);cc=(3*ix[verts][...,None]+np.arange(3)).ravel();vv=grad.ravel();ok=(cc>=0)&(vv!=0);return csr_matrix((vv[ok],(rr[ok],cc[ok])),shape=(len(verts),3*len(active)))
def geom(V):
 z=V[ee[:,1]]-V[ee[:,0]];l=N(z);er=l/le0;de=z/N(z)[:,None]/le0[:,None];Je=jac(ee,np.stack((-de,de),1))
 T=V[ff];e=T[:,1]-T[:,0];f=T[:,2]-T[:,0];v=np.cross(e,f);n0=v/N(v)[:,None];ar=N(v)/ar00;b=np.cross(f,n0)/ar00[:,None];c=np.cross(n0,e)/ar00[:,None];Ja=jac(ff,np.stack((-b-c,b,c),1));B=basis(V)
 return np.r_[er,ar],vstack([Je,Ja])@B
def vel(z,coef):
 v=np.zeros_like(z)
 for k,a in enumerate(coef.reshape(-1,3)):
  if np.linalg.norm(a)<1e-14:continue
  v+=np.einsum('nij,j->ni',weights(z,k),a)
 return v
def flow(V,coef):
 Z=V.copy();# support positions fixed in world, integrate all free vertices near any center, max increment <.5
 p=Z[active];h=1/8
 for _ in range(8):
  k1=vel(p,coef);k2=vel(p+h*.5*k1,coef);k3=vel(p+h*.5*k2,coef);k4=vel(p+h*k3,coef);p+=h*(k1+2*k2+2*k3+k4)/6
 Z[active]=p;P=(Z*S).astype('<f4');assert np.array_equal(P[C!=0],(Q[C!=0]*S).astype('<f4'));return P.astype(float)/S
def metric(V):
 e,a=allMetrics(V);badE=(e<.5)|(e>2);badA=(a<.5)|(a>2);loss=np.maximum(.5-e,0).sum()+np.maximum(e-2,0).sum()+np.maximum(.5-a,0).sum()+np.maximum(a-2,0).sum()
 return {'edgeBad':int(badE.sum()),'areaBad':int(badA.sum()),'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'loss':float(loss)}
V=Q.copy();history=[];old=metric(V)
# LP slack only for violations of current internal trial; preserve previously passing shape.
for it in range(12):
 m,J=geom(V);bad=(m<.5)|(m>2);low=.501;high=1.999;v=np.r_[m-low,high-m];M=vstack([J,-J]);mask=np.r_[bad,bad];slackIDs=np.flatnonzero(mask);ns=len(slackIDs);Z=coo_matrix((np.ones(ns),(slackIDs,np.arange(ns))),shape=(len(v),ns)).tocsr();# hard constraints except currently failed rows
 U=eye(n,format='csr');mat=vstack([hstack([-M,csr_matrix((len(v),n)),-Z]),hstack([U,-U,csr_matrix((n,ns))]),hstack([-U,-U,csr_matrix((n,ns))])],format='csr');obj=np.r_[np.zeros(n),np.full(n,.3),np.full(ns,20.)];b=np.r_[v,np.zeros(2*n)]
 result=linprog(obj,A_ub=mat,b_ub=b,bounds=[(-.08,.08)]*n+[(0,None)]*(n+ns),method='highs',options={'time_limit':10})
 if not result.success:print('FAIL',it,result.message,flush=True);break
 pick=None
 for f in (1.,.5,.25,.125):
  Y=flow(V,result.x[:n]*f);q=metric(Y);e0,a0=allMetrics(V);e1,a1=allMetrics(Y)
  new=((e0>=.5)&(e0<=2)&((e1<.5)|(e1>2))).sum()+((a0>=.5)&(a0<=2)&((a1<.5)|(a1>2))).sum()
  if new==0 and q['loss']<old['loss']-1e-7:
   pick=Y, q, f;break
 if pick is None:print('NO STEP',it,old,flush=True);break
 V,old,f=pick;history.append({'it':it,'step':f,'coefficients':(result.x[:n]*f).tolist(),**old});print('ITER',rr,it,old,flush=True)
 if old['edgeBad']==old['areaBad']==0:break
P=(V*S).astype('<f4');tag=f'{base}-local{rr:g}';f=O/f'{tag}-{angle}.f32';P.tofile(f);
for k,region in zip(keys,regions):P[region].tofile(O/f'{k}-{tag}-{angle}.f32')
out={'scope':__doc__,'radius':rr,'centers':centers.tolist(),'supportRadiiMm':rad.tolist(),'centerMm':center.tolist(),'activeIDs':active.tolist(),'base':base,'angle':angle,'activeVertices':len(active),'history':history,'initial':metric(Q),'final':metric(V),'candidateSHA':H(P.tobytes()),'file':f.name,'releaseReady':False}
(O/f'{tag}-{angle}.json').write_text(json.dumps(out,indent=2));print('FINAL',rr,old,flush=True)
