"""Targeted source-conforming adaptive reserve shoulder blade guard.
Addresses repeated independent parent 26367 depth witness from two
unaccepted endpoints. Margin .094 is a stricter optimization goal only;
full independent .1 numerical surface acceptance remains unchanged."""
class AdaptiveReserve:
 def __init__(self):
  self.b=next(b for b in B if b.b=='scapula')
  fs=np.flatnonzero((F==F[26367,0]).any(1)|(F==F[26367,1]).any(1)|(F==F[26367,2]).any(1))
  pp=[]
  for f in fs:
   n0=96 if f==26367 else 28
   ab=np.array([(i,j)for i in range(n0+1)for j in range(n0+1-i)],float)/n0
   w0=np.c_[ab,1-ab.sum(1)];pp.append(w0@X[F[f]])
  for name in ['h12-screen-tight1930.json.gz','h6-screen-tight1930.json.gz']:
   r=json.load(gzip.open(Path('research/20261231-1930')/name,'rt'))
   pp.append(np.array([a['sourceMm']for b in r['rows']if b['bone']=='scapula'for a in b['adverseWitnesses']]))
  self.X=np.unique(np.concatenate(pp),axis=0);self.j,self.w=g.weights(self.X,lo,n,h)
  d,_,_,flag=self.b.query(self.X);assert not np.any((flag!=0)&(np.abs(d)>1e-6))
  self.reserve=np.maximum(-d,0);self.target=.094;self.parentCount=len(fs)
  self.metric(Y,True)
  print('adaptive source parents',len(fs),'points',len(self.X),'near .094',int((self.last[0]>.094).sum()),flush=True)
 def metric(self,Y,grad=False):
  P=np.einsum('ij,ijk->ik',self.w,Y[self.j]);Q=self.b.back(P);d,f,bc,flag=self.b.query(Q);assert not np.any((flag!=0)&(np.abs(d)>1e-6));dep=np.maximum(-d,0)-self.reserve;ex=np.maximum(dep-self.target,0);G=np.zeros_like(P);loss=float(ex@ex)
  r=dict(loss=loss,nearTarget=int((dep>self.target).sum()),bad=int((dep>.1).sum()),maxExtraMm=float(dep.max(initial=0)),points=len(dep))
  if grad:
   j=np.flatnonzero(ex>0);near=np.einsum('ij,ijk->ik',bc[j],self.b.V[self.b.F[f[j]]]);r0=Q[j]-near;direction=self.b.rot.apply(r0/np.maximum(np.linalg.norm(r0,axis=1)[:,None],1e-15)*np.sign(d[j,None]));G[j]=-2*ex[j,None]*direction
   self.last=(dep,d,f,bc,flag,Q)
   return r,scatter(self.j,self.w,G)
  return r
 def constraints(self,U,trust,inequality):
  dep,d,f,bc,flag,Q=self.last;slack=d+self.reserve+.1;j=np.flatnonzero((slack<np.sqrt(3)*trust+.025)&(flag==0)&(np.abs(d)>1e-9));near=np.einsum('ij,ijk->ik',bc[j],self.b.V[self.b.F[f[j]]]);r=Q[j]-near;direction=self.b.rot.apply(r/np.maximum(np.linalg.norm(r,axis=1)[:,None],1e-15)*np.sign(d[j,None]))
  for k,p in zip(j,direction):
   col=3*self.j[k,:,None]+np.arange(3);coef=-self.w[k,:,None]*p;inequality(col.ravel(),coef.ravel(),max(0.,float(slack[k])-.0003))
  return len(j)
adaptive=AdaptiveReserve()
