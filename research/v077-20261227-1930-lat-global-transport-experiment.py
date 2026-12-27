"""Global rotationally coherent latissimus transport experiment, existing
actual 81.5 degree stock shape, fixed original pose and source topology exactly.
ARAP-style soft positional fit + source-relative contact penalties, not
anatomically validated and not a replacement until all checks pass."""
from pathlib import Path as P
import os,json,time,hashlib
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
src=P('recovery1227-1730/work/lat_visible_contact_LP1730.py').read_text()
exec(compile(src[:src.index('def lp(')],'verified source metrics','exec'))
O=P('recovery1227-1930/work')
# Fixed points are original transformed source coordinates; keep all immutable.
free=np.flatnonzero(~fixed);fix=np.flatnonzero(fixed);vf=np.full(n,-1,int);vf[free]=np.arange(len(free))
i,j=E0.T;edge=X[i]-X[j];w=1/np.maximum(L0,.25)**2
G=coo_matrix((np.r_[w,w],(np.r_[i,j],np.r_[j,i])),shape=(n,n)).tocsr()
degree=np.asarray(G.sum(1)).ravel();degree=np.maximum(degree,1e-8);Lapl=diags(degree)-G
Lff=Lapl[free][:,free].tocsc();fixedRhs=-Lapl[free][:,fix]@Q[fix]
weightNorm=np.bincount(i,weights=w*L0**2,minlength=n)+np.bincount(j,weights=w*L0**2,minlength=n)
near=np.unique(E0[np.isin(E0,free).any(1)]);edgeSel=np.isin(i,near)&np.isin(j,near);ii,jj=i[edgeSel],j[edgeSel];xx=edge[edgeSel];ww=w[edgeSel]
srcVertex={name:np.maximum(-query(b,X[free]),0) for name,b in bones.items()}
sampleNames=['scapula'];sampleSrc={name:np.maximum(-query(bones[name],tsrc),0)for name in sampleNames}
r0=np.repeat(np.arange(len(tf)),3);ci=vf[tf].ravel();ww0=tw.ravel();keep=ci>=0
B=coo_matrix((ww0[keep],(r0[keep],ci[keep])),shape=(len(tf),len(free))).tocsr()
BF=(Q[tf]*tw[:,:,None]*(vf[tf]<0)[:,:,None]).sum(1)
sampleDegree=np.maximum(np.asarray(B@degree[free]).ravel(),1e-8);sampleCoverage=np.asarray(B.T@np.ones(len(tf))).ravel()
sampleCrowd=np.maximum(np.asarray(B@sampleCoverage).ravel(),1)
def local(q,scaled):
 y=q[ii]-q[jj]
 z=ww[:,None,None]*y[:,:,None]*xx[:,None,:]
 C=np.zeros((n,3,3));np.add.at(C,ii,z);np.add.at(C,jj,z)
 U,Sv,Vt=np.linalg.svd(C[near],full_matrices=False)
 sign=np.where(np.linalg.det(U@Vt)<0,-1.,1.);U[:,:,2]*=sign[:,None]
 R=np.repeat(np.eye(3)[None],n,axis=0);R[near]=U@Vt
 if scaled:
  st=(Sv[:,0]+Sv[:,1]+sign*Sv[:,2])/np.maximum(weightNorm[near],1e-9);R[near]*=np.clip(st,np.sqrt(.5),np.sqrt(2))[:,None,None]
 d=w[:,None]*.5*np.einsum('nij,nj->ni',R[i]+R[j],edge)
 rhs=np.zeros((n,3));np.add.at(rhs,i,d);np.add.at(rhs,j,-d)
 return rhs[free]+fixedRhs
def co(q,gain):
 D=np.zeros(len(free));R=np.zeros((len(free),3));C=coo_matrix((len(free),len(free))).tocsc()
 if gain<=0:return diags(D).tocsc(),R
 for name,b in bones.items():
  y=q[free];z=rot[name].inv().apply(y-pos[name])+rest[name];sd=query(b,z);viol=-sd-srcVertex[name]-.075
  ids=np.flatnonzero(viol>0)
  if len(ids):
   grad=rot[name].apply(b.grad(z[ids]));mag=N(grad);good=mag>1e-9;ids=ids[good];grad=grad[good]/mag[good,None]
   target=y[ids]+grad*np.minimum(viol[ids]+.015,3.)[:,None];v=gain*degree[free[ids]]
   D[ids]+=v;R[ids]+=v[:,None]*target
 for name in sampleNames:
  b=bones[name];y=(q[tf]*tw[:,:,None]).sum(1);z=rot[name].inv().apply(y-pos[name])+rest[name];sd=query(b,z);viol=-sd-sampleSrc[name]-.075
  ids=np.flatnonzero(viol>0)
  if len(ids):
   grad=rot[name].apply(b.grad(z[ids]));mag=N(grad);good=mag>1e-9;ids=ids[good];grad=grad[good]/mag[good,None]
   target=y[ids]+grad*np.minimum(viol[ids]+.015,3.)[:,None]
   vv=gain*3*sampleDegree[ids]/sampleCrowd[ids];b0=B[ids];C=C+b0.T@diags(vv)@b0
   R+=b0.T@(vv[:,None]*(target-BF[ids]))
 return C+diags(D),R
def stats(q):
 q=(q*s).astype('<f4').astype(float)/s;assert np.array_equal(q[fixed],Q[fixed])
 ids=np.flatnonzero((q!=Q).any(1));ar,er=geom(q);td=target_depth(q)
 r=metrics(q,ids);df=lambda v:np.maximum(.5-v,0)+np.maximum(v-2,0)
 r.update(worseArea=int((df(ar)>df(ar0)+1e-5).sum()),worseEdge=int((df(er)>df(er0)+1e-5).sum()),targetDepthBeforeDeficit=float(np.maximum(td0-.1,0).sum()),targetDepthAfterDeficit=float(np.maximum(td-.1,0).sum()),targetDepthAfterCount=int((td>.1).sum()),targetDepthAfterMax=float(td.max()),targetDepthNew=int(((td>.1)&(td0<=.1)).sum()),targetDepthWorse=int((td>np.maximum(.1,td0)+1e-6).sum()),maxMove=float(N(q-Q).max()))
 return r,q
rows=[]
for tag,lam,scaled,contact,cap in [('rotation-soft',.2,False,3,4),('elastic-soft',.2,True,3,4),('elastic-strong-contact',.2,True,12,4),('elastic-trust',1,True,8,2),('elastic-wide',.06,True,6,8)]:
 q=Q.copy();baseA=Lff+diags(lam*degree[free]);baseR=lam*degree[free,None]*Q[free]
 for it in range(10):
  rhs=local(q,scaled)+baseR;C,contactR=co(q,contact);new=splu((baseA+C).tocsc()).solve(rhs+contactR)
  delta=new-q[free];ds=N(delta);new=q[free]+delta*np.minimum(1,.65/np.maximum(ds,1e-12))[:,None]
  delta=new-Q[free];ds=N(delta);q[free]=Q[free]+delta*np.minimum(1,cap/np.maximum(ds,1e-12))[:,None]
  if it in (3,9):
   st,verified=stats(q);st.update(tag=tag,lambdaFit=lam,scaled=scaled,contact=contact,cap=cap,it=it)
   st['passing']=not any(st[k] for k in ['newArea','newEdge','newBone','worseBone','worseArea','worseEdge','targetDepthNew','targetDepthWorse']) and st['targetDepthAfterDeficit']<st['targetDepthBeforeDeficit'] and st['targetDeficitAfter']<=st['targetDeficitBefore']+1e-6
   file=O/f'1930-lat-global-{tag}-{it}.f32';(verified*s).astype('<f4').tofile(file);st['file']=file.name;st['sha']=H(file);rows.append(st)
   (O/'1930-lat-global-transport-result.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,sourceBeforeSHA=hashlib.sha256((Q*s).astype('<f4').tobytes()).hexdigest(),releaseReady=False),indent=2))
   print(tag,it,st['areaBadAfter'],st['edgeBadAfter'],st['targetBadAfter'],round(st['targetDepthAfterDeficit'],3),st['newArea'],st['newEdge'],st['newBone'],st['worseBone'],st['worseArea'],st['worseEdge'],st['passing'],flush=True)
 print('finished',tag,flush=True)
print('COMPLETE',len(rows),flush=True)
