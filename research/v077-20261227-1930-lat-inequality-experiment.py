"""Global inequality projection from coherent lat transport. Existing
source fixed points exactly preserved; exact nonlinear metrics independent.
Static research, not release or clinical evidence."""
from pathlib import Path as P
import json,numpy as np,hashlib
from scipy.sparse import coo_matrix
src=P('recovery1227-1730/work/lat_visible_contact_LP1730.py').read_text()
exec(compile(src[:src.index('def lp(')],'verified source metrics','exec'))
O=P('recovery1227-1930/work')
invm=(~fixed).astype(float);free=np.flatnonzero(~fixed)
fi=np.flatnonzero((~fixed[F]).any(1)&good);f=F[fi];ao=A0[fi]
ei=np.flatnonzero((~fixed[E]).any(1));e=E[ei];ll=L[ei]
# No relaxation of original nonlinear acceptance limits.
# Conservative interior for baseline-qualified elements where possible.
arLo=np.minimum(ar0[fi],.50002);arHi=np.maximum(ar0[fi],1.99998)
erLo=np.minimum(er0[ei],.50002);erHi=np.maximum(er0[ei],1.99998)
def step(q,ids,grad,delta,relax=.8):
 if not len(ids):return
 g=grad*invm[ids,:,None] if False else grad*invm[ids][:,:,None]
 den=(grad*g).sum((1,2));ok=den>1e-24;ids=ids[ok];g=g[ok];delta=delta[ok]/den[ok]
 corr=g*delta[:,None,None];length=N(corr.reshape(-1,3)).reshape(corr.shape[:2]);r=np.maximum(length.max(1),1e-12);corr*=np.minimum(1,.35/r)[:,None,None]
 d=np.zeros_like(q);cnt=np.zeros(n);np.add.at(d,ids.ravel(),corr.reshape(-1,3));np.add.at(cnt,ids.ravel(),(invm[ids]>0).ravel())
 q+=relax*d/np.maximum(cnt[:,None],1)
def shape(q):
 u=q[e[:,1]]-q[e[:,0]];le=N(u);rr=le/ll;delta=np.clip(rr,erLo,erHi)-rr;ids=np.flatnonzero(abs(delta)>1e-8)
 v=u[ids]/np.maximum(le[ids,None],1e-15)/ll[ids,None];step(q,e[ids],np.stack([-v,v],1),delta[ids],1.15)
 u=q[f[:,1]]-q[f[:,0]];v=q[f[:,2]]-q[f[:,0]];c=np.cross(u,v);l=N(c);rr=l/ao;delta=np.clip(rr,arLo,arHi)-rr;ids=np.flatnonzero(abs(delta)>1e-8);nr=c[ids]/np.maximum(l[ids,None],1e-15)
 g1=np.cross(v[ids],nr)/ao[ids,None];g2=np.cross(nr,u[ids])/ao[ids,None];step(q,f[ids],np.stack([-g1-g2,g1,g2],1),delta[ids],1.15)
 return len(ids)
# Original vertices and affected face centroids, full three moving bone sample guards.
Sidx=np.r_[np.c_[free,free,free],f];Sb=np.r_[np.c_[np.ones(len(free)),np.zeros((len(free),2))],np.full((len(f),3),1/3)]
ssrc=(X[Sidx]*Sb[:,:,None]).sum(1);sbase=(Q[Sidx]*Sb[:,:,None]).sum(1)
srcDep={k:np.maximum(-query(b,ssrc),0)for k,b in bones.items()}
lim={k:np.maximum(.09998,depth(k,b,sbase)-srcDep[k]) for k,b in bones.items()}
def contact(q,targetGain=.65,otherGain=.9):
 p=(q[Sidx]*Sb[:,:,None]).sum(1)
 for name,b in bones.items():
  z=rot[name].inv().apply(p-pos[name])+rest[name];sd=query(b,z);dep=np.maximum(-sd,0)-srcDep[name];bad=np.flatnonzero(dep>lim[name])
  if len(bad):
   gr=rot[name].apply(b.grad(z[bad]));nl=N(gr);ok=nl>1e-12;bad=bad[ok];gr=gr[ok]/nl[ok,None]
   step(q,Sidx[bad],gr[:,None,:]*Sb[bad,:,None],(dep-lim[name])[bad]+1e-5,otherGain)
 if targetGain>0:
  name='scapula';b=bones[name];p=(q[tf]*tw[:,:,None]).sum(1);z=rot[name].inv().apply(p-pos[name])+rest[name];sd=query(b,z);src=np.maximum(-query(b,tsrc),0);dep=np.maximum(-sd,0)-src;bad=np.flatnonzero(dep>.085)
  if len(bad):
   gr=rot[name].apply(b.grad(z[bad]));nl=N(gr);ok=nl>1e-12;bad=bad[ok];gr=gr[ok]/nl[ok,None];step(q,tf[bad],gr[:,None,:]*tw[bad,:,None],(dep-.085)[bad],targetGain)
def stats(q):
 q=(q*s).astype('<f4').astype(float)/s;assert np.array_equal(q[fixed],Q[fixed]);ids=np.flatnonzero((q!=Q).any(1));ar,er=geom(q);td=target_depth(q);r=metrics(q,ids);df=lambda v:np.maximum(.5-v,0)+np.maximum(v-2,0)
 r.update(worseArea=int((df(ar)>df(ar0)+1e-5).sum()),worseEdge=int((df(er)>df(er0)+1e-5).sum()),targetDepthBeforeDeficit=float(np.maximum(td0-.1,0).sum()),targetDepthAfterDeficit=float(np.maximum(td-.1,0).sum()),targetDepthAfterCount=int((td>.1).sum()),targetDepthAfterMax=float(td.max()),targetDepthNew=int(((td>.1)&(td0<=.1)).sum()),targetDepthWorse=int((td>np.maximum(.1,td0)+1e-6).sum()),maxMove=float(N(q-Q).max()))
 r['passing']=not any(r[k] for k in ['newArea','newEdge','newBone','worseBone','worseArea','worseEdge','targetDepthNew','targetDepthWorse']) and r['targetDepthAfterDeficit']<r['targetDepthBeforeDeficit'] and r['targetDeficitAfter']<=r['targetDeficitBefore']+1e-6
 return r,q
rows=[]
for tag,alpha in [('rotation-quarter',.25),('rotation-full',1)]:
 raw=np.fromfile(O/'1930-lat-global-rotation-soft-3.f32','<f4').reshape(-1,3).astype(float)/s;q=Q+alpha*(raw-Q);q[fixed]=Q[fixed]
 for it in range(251):
  shape(q)
  if it%3==0:contact(q,targetGain=.6 if it<100 else .1 if it<180 else 0)
  q[fixed]=Q[fixed]
  if it in [0,25,75,150,250]:
   r,v=stats(q);r.update(it=it,tag=tag,alpha=alpha)
   file=O/f'1930-lat-inequality-{tag}-{it}.f32';(v*s).astype('<f4').tofile(file);r['file']=file.name;r['sha']=H(file);rows.append(r)
   (O/'1930-lat-inequality-result.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
   print(tag,it,r['newArea'],r['newEdge'],r['worseArea'],r['worseEdge'],r['newBone'],r['worseBone'],r['targetDepthAfterDeficit'],r['targetDepthWorse'],r['targetDeficitAfter'],r['passing'],flush=True)
print('COMPLETE',len(rows),flush=True)
