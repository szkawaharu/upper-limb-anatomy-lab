"""Bounded sequential native-knot local area repair for 80–90. All free
selected support, previous pose delta carried, L1 penalty on deviation.
Independent full continuous proof required; no static-only adoption."""
import p90_native_guard90
from pec_chart2030 import *
from temporal_shared_field import normalized_volume_gradient
from scipy.sparse import coo_matrix,eye,hstack,vstack
from scipy.optimize import linprog
O=P('recovery1226-1830/work/next90');p=O/'1830-p90-trap-80-90-initial.npz';c=PecChart(p);raw=J(O/'1830-p90-trap-80-90-initial.json')['rows'];X,F,C=c.X,c.F,c.C
E0=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L0=N(X[E0[:,1]]-X[E0[:,0]]);E=E0[L0>=.5];L=L0[L0>=.5];AA=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);z=X[F]-ctr;V0=float(np.einsum('ij,ij->i',z[:,0],np.cross(z[:,1],z[:,2])).sum()/6)
bad=np.array(sorted({i for v in raw for i in v['areaBad']}),int);edgeBad=np.array(sorted({i for v in raw for i in v['edgeBad']}),int);seed=np.unique(np.r_[F[bad].ravel(),E[edgeBad].ravel()]);ids=seed[C[seed]==0];vm=np.full(len(X),-1,int);vm[ids]=np.arange(len(ids));mask=vm>=0;fi=np.flatnonzero(mask[F].any(1));ei=np.flatnonzero(mask[E].any(1));f=F[fi];e=E[ei];a0=AA[fi];l0=L[ei];nv=len(ids);n=3*nv
assert all(set(v['areaBad']).issubset(set(fi))and set(v['edgeBad']).issubset(set(ei))for v in raw)
I=eye(n,format='csr');Z=lambda m,k:coo_matrix((m,k));Q=c.Q.copy();history=[];previous=np.zeros((nv,3));total=0
def calc(q):
 u=q[f[:,1]]-q[f[:,0]];v=q[f[:,2]]-q[f[:,0]];cr=np.cross(u,v);ar=N(cr)/a0;normal=cr/np.maximum(N(cr)[:,None],1e-20);g1=np.cross(v,normal)/a0[:,None];g2=np.cross(normal,u)/a0[:,None];GA=np.stack([-g1-g2,g1,g2],1)
 u=q[e[:,1]]-q[e[:,0]];er=N(u)/l0;g=u/np.maximum(N(u)[:,None],1e-20)/l0[:,None];GE=np.stack([-g,g,np.zeros_like(g)],1);ix=np.r_[vm[f],np.pad(vm[e],((0,0),(0,1)),constant_values=-1)];grad=np.r_[GA,GE];rat=np.r_[ar,er];vol,vg=normalized_volume_gradient(q,F,V0,ctr);return rat,ix,grad,vol,vg
def screen(q):
 ar,_,_,vol,_=calc(q);return int(((ar<.5)|(ar>2)).sum())+int(not .95<=vol<=1.05),float(ar.min()),float(ar.max()),float(vol)
for k,st in enumerate(c.steps):
 q0=c.world(int(st)).copy();q=q0.copy();q[ids]+=previous
 if k==0:assert screen(q)[0]==0;history.append(dict(elev=float(st/32),bad=0,maxMove=0));continue
 best=(screen(q)[0],q.copy(),screen(q));it=0
 for it in range(12):
  rat,ix,grad,vol,vg=calc(q);lo=np.maximum(.5,np.minimum(.503,rat));hi=np.minimum(2,np.maximum(1.997,rat));lo=np.where(rat<.5,.506,lo);hi=np.where(rat>2,1.994,hi);step=.025 if it<3 else .05
  rr=[];cc=[];vals=[];rhs=[];nr=0
  def add(ii,gg,b):
   global nr
   ii=np.asarray(ii);gg=np.asarray(gg);b=np.asarray(b);ok=np.broadcast_to(ii[:,:,None]>=0,gg.shape);rr.append(np.broadcast_to(np.arange(nr,nr+len(ii))[:,None,None],gg.shape)[ok]);cc.append((ii[:,:,None]*3+np.arange(3))[ok]);vals.append(gg[ok]);rhs.append(b);nr+=len(ii)
  move=step*np.sum(np.abs(grad)*(ix>=0)[:,:,None],axis=(1,2));sel=(rat-lo)<move+.002;add(ix[sel],-grad[sel],(rat-lo)[sel]);sel=(hi-rat)<move+.002;add(ix[sel],grad[sel],(hi-rat)[sel]);gg=vg[ids][None];add(vm[ids][None],gg,np.array([1.0497-vol]));add(vm[ids][None],-gg,np.array([vol-.9501]))
  M=coo_matrix((np.concatenate(vals),(np.concatenate(rr),np.concatenate(cc))),shape=(nr,n)).tocsr();d=np.concatenate(rhs);offset=(q[ids]-q0[ids]).ravel();prev=previous.ravel()
  A=vstack([hstack([M,Z(nr,n),Z(nr,n)]),hstack([I,-I,Z(n,n)]),hstack([-I,-I,Z(n,n)]),hstack([I,Z(n,n),-I]),hstack([-I,Z(n,n),-I])],format='csr');b=np.r_[d,-offset,offset,prev-offset,offset-prev]
  sol=linprog(np.r_[np.zeros(n),np.full(n,.15),np.ones(n)],A_ub=A,b_ub=b,bounds=[(-step,step)]*n+[(0,None)]*(2*n),method='highs',options={'time_limit':3})
  if sol.x is None:break
  dx=sol.x[:n].reshape(nv,3);trial=q.copy();trial[ids]+=dx;trial[ids]=(trial[ids]*s).astype('<f4').astype(float)/s;m=screen(trial);q=trial
  if m[0]<=best[0]:best=(m[0],q.copy(),m)
  if m[0]==0:break
 q=best[1];Q[k,ids]=(q[ids]*s).astype('<f4');previous=Q[k,ids].astype(float)/s-q0[ids];total+=best[0];row=dict(elev=float(st/32),bad=best[0],ratio=best[2][1:3],volume=best[2][3],maxMove=float(N(previous).max()),iterations=it+1);history.append(row)
 if k%8==0 or k==len(c.steps)-1:print(k,row,'total',total,flush=True)
assert np.array_equal(Q[0],c.Q[0])and np.array_equal(Q[:,C!=0],c.Q[:,C!=0])
out=O/'1830-p90-trap-80-90-sequential.npz';np.savez_compressed(out,rest=X,sourceFaces=F,classes=C,anglesDeg=c.A,nodesWorldFloat32=Q);out.with_suffix('.json').write_text(json.dumps(dict(scope=__doc__,sourceSHA=H(p),candidateSHA=H(out),changedFaceIds=list(range(len(F))),localVertices=ids.tolist(),localFaces=fi.tolist(),rows=history,allStatic=total==0),indent=2));print('candidate',H(out),'total',total,flush=True)
