"""Target denser clavicle/scapula depth witnesses on the protected local
H2 patch; retain every true owner support and outer boundary. Dense
vertex/edge/child-centroid and original sparse samples all guarded.
No relaxed depth/material gates; independent exact source contact
and whole-82 checks still required."""
from pathlib import Path
import numpy as np,json,hashlib,time,importlib.util,sys,itertools
from types import SimpleNamespace
from scipy.spatial.transform import Rotation
# Reuse source/dense bone loader but not its audit loop.
s=Path('research/20261231-1630/dense-local-h2-bone1630.py').read_text()
exec(compile(s[:s.index('out=[];summary=')],'dense-source-prep','exec'))
lp=load('lp','research/20261231-1030/tangent-step1030.py')
ss=Path('research/20261231-1030/tangent-step1030.py').read_text().replace(" A=coo_matrix((vu,(ru,cu))"," extra=m.extraInequalities(Y,trust,inequality,off)\n for c,x in m.charts.items():\n  for j in x.fixed:\n   for k in range(3):equality([3*int(j)+k],[1.])\n A=coo_matrix((vu,(ru,cu))").replace("'variables':N,","'variables':N,'extraGuard':extra,")
exec(compile(ss,'dense-h2-lp','exec'),lp.__dict__)
gsrc=Path('research/20261231-1000/component-grid1000.py').read_text();exec(gsrc[gsrc.index('def tetra_edges('):gsrc.index('def metrics(')])
asrc=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(asrc[asrc.index('def met('):asrc.index('def proj(')])
tag='middle-last-local-h2-1600-dense1630';L=np.load('../grid1500/middle-last-local-h2-1600.npz');lo=L['lo'];n=L['n'];h=2.;hi=lo+(n-1)*2;Y=L['field'].copy();base=Y.copy();T=L['referenceRotation'];node=np.indices(tuple(n)).reshape(3,-1).T*2+lo;N0=len(node);ia,ib=tetra_edges(n)
# Same dense sample schedule (already assembled exact source points);
# additionally retain all original source vertex/edge/face samples.
orig=np.fromfile(D/'middle-canonical1430/canonical-mm.f64','<f8').reshape(-1,3);fo=np.fromfile(D/'middle-canonical1430/faces.u32','<u4').reshape(-1,3);eo=np.unique(np.sort(fo[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);origP=np.r_[orig,orig[eo].mean(1),orig[fo].mean(1)]
inside=lambda p:((p>=lo)&(p<=hi)).all(1);Pts=np.r_[X0[inside(X0)],origP[inside(origP)]];jj,ww=weights(Pts,lo,n,2.)
p0=np.einsum('ij,ijk->ik',ww,Y[jj]);fixed0=L['fixed'];N=len(Pts)
def pos(U):return np.einsum('ij,ijk->ik',ww,U[jj])
def scatter(j,w,G):
 v=(w[:,:,None]*G[:,None,:]).reshape(-1,3);return np.stack([np.bincount(j.ravel(),weights=v[:,k],minlength=N0)for k in range(3)],1)
class B:
 def __init__(self,b):
  self.id=b;self.V,self.F=mesh(bones[b]);self.lo=self.V.min(0);self.hi=self.V.max(0);self.rot=Rotation.from_quat(rig[b]['q']);self.p=np.array(rig[b]['p'])/S;self.rest=np.array(rig[b]['rest'])/S;self.M=nd.Mesh(self.V,self.F);near=lambda p:((p>=self.lo-1)&(p<=self.hi+1)).all(1);self.ids=np.flatnonzero(near(self.back(p0))|near(Pts));self.src=Pts[self.ids]
  self.reserve=np.maximum(-self.query(self.src)[0],0);self.init=np.maximum(-self.query(self.back(p0[self.ids]))[0],0)-self.reserve
 def back(self,p):return self.rot.inv().apply(p-self.p)+self.rest
 def query(self,p):
  d,f,bc,flag,_=self.M.query(p,threads=3);assert not np.any((flag!=0)&(np.abs(d)>1e-6));return d,f,bc,flag
 def metric(self,p,grad=False):
  Q=self.back(p[self.ids]);d,f,bc,fl=self.query(Q);dep=np.maximum(-d,0)-self.reserve;ex=np.maximum(dep-.1,0);q=dict(bone=self.id,bad=int((dep>.1).sum()),new=int(((dep>.1)&(self.init<=.1)).sum()),worse=int((dep>np.maximum(self.init,.1)+1e-6).sum()),maxExtra=float(dep.max(initial=0)),severity=float(ex@ex),loss=float(ex@ex+.1*ex.sum()))
  if not grad:return q
  near=np.einsum('ij,ijk->ik',bc,self.V[self.F[f]]);v=Q-near;nr=np.linalg.norm(v,axis=1);direc=self.rot.apply(v/np.maximum(nr[:,None],1e-15)*np.sign(d[:,None]));self.last=(d,dep,direc,fl);G=-(2*ex+.1*(ex>0))[:,None]*direc;return q,scatter(jj[self.ids],ww[self.ids],G)
BB=[B(x)for x in ['clavicle','scapula','humerus']]
nselect=[]
for bone in BB:
 bad=bone.ids[bone.init>.1];nselect.extend(jj[bad][ww[bad]>1e-12].tolist())
pick=np.setdiff1d(np.unique(nselect),fixed0);touch=np.isin(ia,pick).any(1)|np.isin(ib,pick).any(1);free=np.setdiff1d(np.unique(np.r_[ia[touch].ravel(),ib[touch].ravel()]),fixed0);fixed=np.setdiff1d(np.arange(N0),free);assert len(free)>0
print('patch samples',len(Pts),'free nodes',len(free),'initial',[(b.id,len(b.ids),int((b.init>.1).sum()))for b in BB],flush=True)
def metric(U,grad=False):
 p=pos(U);A=J(U,ia,ib,h);mat=met(A);Q=T.T@A;v=np.linalg.eigvalsh((Q+Q.transpose(0,2,1))*.5)[:,0];mat.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()));G=np.zeros_like(U);rows=[]
 for b in BB:
  if grad:q,g=b.metric(p,True);G+=g
  else:q=b.metric(p)
  rows.append(q)
 loss=sum(x['loss']for x in rows)+.02*np.sum((U-base)**2);r=dict(rows=rows,material=mat,bad=sum(x['bad']for x in rows),new=sum(x['new']for x in rows),worse=sum(x['worse']for x in rows),loss=float(loss),maxExtra=max(x['maxExtra']for x in rows),severity=sum(x['severity']for x in rows))
 if grad:G+=.04*(U-base);G[fixed]=0;return r,{0:G}
 return r
def extra(U,trust,inequality,off):
 J0=J(U[0],ia,ib,h);Q=T.T@J0;ev,V0=np.linalg.eigh((Q+Q.transpose(0,2,1))*.5);mono=0;depRows=0
 for i,j in zip(*np.where(ev<.04+6*trust/h)):
  e=V0[i,:,j];gradient=T@np.outer(e,e);gg=-gradient.T/h;aa=3*ia[i,:,None]+np.arange(3);bb=3*ib[i,:,None]+np.arange(3);inequality(np.r_[aa.ravel(),bb.ravel()],np.r_[-gg.ravel(),gg.ravel()],max(0.,float(ev[i,j]-.01201)));mono+=1
 for b in BB:
  d,dep,dr,fl=b.last
  slack=np.maximum(b.init,.1)-dep
  ids=np.flatnonzero((slack<np.sqrt(3)*trust+.03)&(fl==0)&(np.abs(d)>1e-8)&(d<0)&np.isin(jj[b.ids],free).any(1))
  for i in ids:
   k=b.ids[i];cols=3*jj[k,:,None]+np.arange(3);v=-ww[k,:,None]*dr[i];inequality(cols.ravel(),v.ravel(),max(0.,float(slack[i])-.00005));depRows+=1
 return dict(mono=mono,depthGuard=depRows)
g=SimpleNamespace(J=J);ch=SimpleNamespace(ia=ia,ib=ib,surf=np.ones(len(ia),bool),V=np.zeros((0,0)),support=np.empty(0,int),fixed=fixed);m=SimpleNamespace(g=g,h=h,charts={0:ch},offset=np.array([0,N0]),flatten=lambda V:V[0].ravel(),extraInequalities=extra)
q0=metric(Y);hist=[q0];trust=.08
for it in range(14):
 q,G0=metric(Y,True);d,meta=lp.lp_direction(m,{0:Y},G0,{},trust,.00002)
 if d is None:trust*=.5;continue
 d=d.reshape(-1,3);alpha=1.;accept=False
 for step in range(9):
  U=Y+alpha*d;U[fixed]=Y[fixed];v=metric(U)
  if not(v['material']['badTets']or v['material']['monoBad']or v['new']or v['worse']) and v['bad']<=q['bad'] and v['loss']<q['loss']-1e-8:accept=True;break
  alpha*=.5
 if accept:Y=U;trust=min(.15,max(.008,trust*(1.3 if alpha>=.5 else .65)))
 else:trust*=.5;v=q;alpha=0.
 hist.append(dict(iteration=it+1,alpha=alpha,LP=meta,**v));print(it+1,alpha,v['bad'],v['maxExtra'],v['severity'],trust,flush=True)
 if trust<.006:break
r=metric(Y);assert np.array_equal(Y[fixed0],base[fixed0])and not(r['material']['badTets']or r['material']['monoBad']or r['new']or r['worse'])
for b in BB:b.M.close()
f=Path('../grid1500')/(tag+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=Y,referenceRotation=T,fixed=fixed0,free=np.flatnonzero(np.any(Y!=L['base'],axis=1)),base=L['base']);rec=dict(scope='Dense source patch target; no new original ownership or release.',seed='middle-last-local-h2-1600',initial=q0,final=r,history=hist,fieldSHA=H(Y.tobytes()),fileSHA=H(f.read_bytes()),changedNodes=int(np.any(Y!=base,axis=1).sum()),maxNodeDelta=float(np.linalg.norm(Y-base,axis=1).max()),releaseReady=False);(Path('../grid1500')/(tag+'.json')).write_text(json.dumps(rec,indent=2));print(r,flush=True)
