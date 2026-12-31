"""Local original-source relative order proposals for actual mixed
LAT/stock muscle witnesses. Use a separating axis from the SOURCE
triangle pair and transport with the unchanged stock triangle's oriented
local frame. This keeps consistent side for close source neighbors instead
of switching signs each posed SAT step. Only a numerical local objective:
nonmanifold stock surfaces have no asserted inside/outside or clinical
ordering. Full independent exact contact census remains the judge."""
from pathlib import Path
import numpy as np,json,gzip
class SourceOrder:
 def __init__(self,g,ch,mode):
  self.ch=ch;self.rows=[];R=Path('/tmp/stock-component1000');sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==90)
  P=Path('../grid1200');W=Path('../grid1230');label=f'commonrefine-{mode}-h12-p000-w2.5';D=P/(label+'-part');X=np.fromfile(D/f'{mode}-source-mm.bin','<f8').reshape(-1,3)
  q=json.load(open(D/'receipt.json'));assert g.H(X.tobytes())==q['sourceMmSHA']
  xi=[];ns=[];qs=[];weights=[]
  for k in ['v58Serratus','v59TrapLower','v58RhomboidMajor','v60DeltPost']:
   rec=next(x for x in sr['source']if x['id']==k)
   def rd(path,rec,dtype):
    b=(path/rec['name']).read_bytes();assert g.H(b)==rec['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
   rest=rd(R/'reference',rec['files']['rest'],'<f4').astype(float)/g.S;f=rd(R/'reference',rec['files']['faces'],'<u4');posed=rd(R,pose['files'][k],'<f4').astype(float)/g.S
   rows=json.load(gzip.open(W/f'{label}-{k}-ledger.json.gz'))['witnesses'];A=g.X[g.F[[r['parent']for r in rows]]];B=rest[f[[r['stockFace']for r in rows]]];C=posed[f[[r['stockFace']for r in rows]]]
   ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;ec=C[:,[1,2,0]]-C;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);nc=np.cross(ec[:,0],ec[:,1])
   ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);norm=np.linalg.norm(ax,axis=2);valid=norm>1e-10;ax=ax/np.maximum(norm[:,:,None],1e-10)
   pp=np.einsum('nvc,nkc->nvk',A,ax);qq=np.einsum('nvc,nkc->nvk',B,ax);g1=pp.max(1)-qq.min(1);g2=qq.max(1)-pp.min(1);v=np.where(np.c_[valid,valid],np.c_[g1,g2],np.inf);ii=v.argmin(1);r=np.arange(len(v));gap=-v[r,ii];K=ax.shape[1];n0=ax[r,ii%K]*np.where(ii<K,1.,-1.)[:,None]
   # Align transport with longest stock-source edge and coherent orientation.
   e=np.argmax(np.linalg.norm(eb,axis=2),axis=1);u=eb[r,e];u=u/np.maximum(np.linalg.norm(u,axis=1)[:,None],1e-10);n=nb/np.maximum(np.linalg.norm(nb,axis=1)[:,None],1e-10);v0=np.cross(n,u)
   U=ec[r,e];U=U/np.maximum(np.linalg.norm(U,axis=1)[:,None],1e-10);N=nc/np.maximum(np.linalg.norm(nc,axis=1)[:,None],1e-10);V=np.cross(N,U)
   n1=U*np.einsum('ij,ij->i',n0,u)[:,None]+V*np.einsum('ij,ij->i',n0,v0)[:,None]+N*np.einsum('ij,ij->i',n0,n)[:,None];n1/=np.maximum(np.linalg.norm(n1,axis=1)[:,None],1e-10)
   centroid=np.linalg.norm(A.mean(1)-B.mean(1),axis=1);keep=(gap>.03)&(gap<14)&(centroid<25)&(np.linalg.norm(nb,axis=1)>1e-8)&(np.linalg.norm(nc,axis=1)>1e-8);count=int(keep.sum());print("source-order close source pairs",mode,k,count,"/",len(rows),flush=True)
   if not count:continue
   vv=np.array([r['childVertices']for r in rows],int)[keep];n1=n1[keep];bound=np.einsum('nvc,nc->nv',C[keep],n1).min(1)-.05
   self.rows.append((k,sum(len(x)for x in xi),count));xi.append(vv);ns.append(n1);qs.append(bound);weights.append(np.full(count,800./count))
  a=np.concatenate(xi);self.n=np.concatenate(ns);self.q=np.concatenate(qs);self.weights=np.concatenate(weights);ids,inv=np.unique(a.ravel(),return_inverse=True);self.child=inv.reshape(-1,3);self.j,self.w=g.weights(X[ids],ch.lo,ch.n,ch.h)
 def metric(self,Y,gradient=False):
  P=np.einsum('ij,ijk->ik',self.w,Y[self.j]);tri=P[self.child];pr=np.einsum('nvc,nc->nv',tri,self.n);sel=np.argmax(pr,axis=1);r=np.arange(len(sel));d=np.maximum(pr[r,sel]-self.q,0);loss=float(np.dot(self.weights,d*d))
  q={'sourceNeighborRows':len(d),'sourceNeighborViolation':int((d>0).sum()),'sourceNeighborLoss':loss,'sourceNeighborPerMuscle':{k:{'rows':c,'adverse':int((d[i:i+c]>0).sum()),'loss':float(np.dot(self.weights[i:i+c],d[i:i+c]**2))}for k,i,c in self.rows}}
  if not gradient:return q
  gg=2*self.weights[:,None]*d[:,None]*self.n;ix=self.child[r,sel];v=np.stack([np.bincount(ix,weights=gg[:,i],minlength=len(P))for i in range(3)],1);return q,self.ch.scatter(self.j,self.w,v)
