"""Apply dynamically refreshed actual closed chart signed-point depth
to the existing paired material optimization. No new attachment choices.
Original whole source raw query points, same partition triangles, exact
frozen owner/guard and per-material limits; experimental only."""
from pathlib import Path
import sys
s=Path('research/20261231-1300/joint-lat-serratus1300.py').read_text()
# Separate output prefix and keep original source/chart inputs.
s=s.replace("label=f'joint-native-serratus-{mode}-h12'","label=f'symdepth-native-serratus-{mode}-h12'")
position=s.index('def met(Y,grad=False):')
extra='''
wd=load('wd','research/20261231-1330/whole-depth1330.py');nd=load('nd','research/20261231-1330/native-depth1330.py')
class SymDepth:
 def __init__(self):
  self.X=[Xa,Xb];self.F=[Fa,Fb];self.N=[len(g.X),len(sx)]
  assert len(Xa)>=len(g.X) and np.max(np.abs(Xa[:len(g.X)]-g.X))<1e-8
  assert len(Xb)>=len(sx) and np.array_equal(Xb[:len(sx)],sx)
  self.map=[g.weights(self.X[i],ch[i].lo,ch[i].n,h)for i in range(2)]
  self.source=[];self.init=[];self.W=[];self.NR=[];self.last=None
  Ys=[Z[i]['field']for i in range(2)]
  for i in range(2):
   j=1-i;X=self.X[i][:self.N[i]];S=wd.surf(self.X[j],self.F[j]);assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(S[0])
   with nd.Mesh(self.X[j],self.F[j]) as mesh:d,f,b,flag,w=mesh.query(X)
   assert not np.any((flag!=0)&(np.abs(d)>.001)),np.unique(flag,return_counts=True);self.source.append(np.maximum(-d,0))
   f=self.F[i];area=np.linalg.norm(np.cross(self.X[i][f[:,1]]-self.X[i][f[:,0]],self.X[i][f[:,2]]-self.X[i][f[:,0]]),axis=1)/2
   # Equal weighting in each direction and area-aware raw sample weights.
   # Raw vertices own their local partition triangle contributions; no
   # threshold change. Floor avoids ignoring vertices near tiny cells.
   a=np.bincount(f.ravel(),weights=np.repeat(area/3,3),minlength=len(self.X[i]))[:self.N[i]]
   a=np.maximum(a,np.median(a[a>0])*.05);a=a/a.mean()
   self.W.append(a)
  V=self.positions(Ys)
  for i in range(2):
   with nd.Mesh(V[1-i],self.F[1-i]) as mesh:d,f,b,flag,w=mesh.query(V[i][:self.N[i]])
   assert not np.any((flag!=0)&(np.abs(d)>.001)),np.unique(flag,return_counts=True)
   dep=np.maximum(-d,0)-self.source[i];self.init.append(dep);self.NR.append(np.maximum(dep,.1))
 def positions(self,Y):
  return [np.einsum('ij,ijk->ik',w,Y[i][j])for i,(j,w)in enumerate(self.map)]
 def get(self,Y,gradient=False):
  V=self.positions(Y);G=[np.zeros_like(v)for v in V];res=[];loss=0.
  for i in range(2):
   j=1-i;X=V[i][:self.N[i]]
   with nd.Mesh(V[j],self.F[j]) as mesh:d,f,b,flag,winding=mesh.query(X)
   unresolved=int(((flag!=0)&(np.abs(d)>.001)).sum())
   added=np.maximum(-d,0)-self.source[i];dep=np.maximum(added-.1,0);new=np.maximum(added-self.NR[i],0)
   # Nonregression soft target: penalize newly adverse or worsened
   # source point separately; exact acceptance reports every new point.
   w=self.W[i];part=float(np.sum(w*(dep*dep+8*new*new)));loss+=part
   q={'query':i,'adverse':int((added>.1).sum()),'maxAdditionalMm':float(added.max(initial=0)),'newAdverse':int(((added>.1)&(self.init[i]<=.1)).sum()),'worsenedAboveReserve':int((new>1e-6).sum()),'weightedLoss':part,'severitySquared':float(dep@dep),'newDepthSeveritySquared':float(new@new),'unresolvedRaySigns':unresolved,'windingOverOne':int((winding>1).sum())}
   if gradient:
    active=np.flatnonzero(dep+8*new>1e-9);assert not np.any(flag[active]),np.unique(flag[active],return_counts=True)
    ids=self.F[j][f[active]];bc=b[active];cp=np.einsum('ij,ijk->ik',bc,V[j][ids]);delta=X[active]-cp;dist=np.linalg.norm(delta,axis=1);assert np.max(np.abs(dist-np.abs(d[active])),initial=0)<1e-7
    gg=-2*w[active,None]*(dep+8*new)[active,None]*delta/np.maximum(dist[:,None],1e-15)*np.sign(d[active,None]);G[i][active]+=gg;np.add.at(G[j],ids.ravel(),(-bc[:,:,None]*gg[:,None,:]).reshape(-1,3))
   res.append(q)
  self.last=res
  if not gradient:return loss,res
  return loss,res,{i:ch[i].scatter(*self.map[i],G[i])for i in range(2)}
depth=SymDepth()
'''
s=s[:position]+extra+s[position:]
s=s.replace("G={0:ch[0].gradproject(GG[0]*8+g0*4+b0[2]*8),1:ch[1].gradproject(GG[1]*8+g1*.6+b1[2]*8)}","dr,rows,DG=depth.get(Y,True);G={0:ch[0].gradproject(GG[0]*.25+g0*4+b0[2]*8+DG[0]*5),1:ch[1].gradproject(GG[1]*.25+g1*.6+b1[2]*8+DG[1]*5)}")
s=s.replace("b1=bone[1].metric(Y[1])\n loss=8*c['proxyLoss']+4*v['coverageLoss']+.6*s+8*(b0[0]+b1[0]);","b1=bone[1].metric(Y[1]);dr,rows=depth.get(Y)\n loss=.25*c['proxyLoss']+4*v['coverageLoss']+.6*s+8*(b0[0]+b1[0])+5*dr;")
s=s.replace("'knownBoneCounts':[b0[1],b1[1]],'loss':loss","'knownBoneCounts':[b0[1],b1[1]],'symmetricDepth':rows,'symmetricDepthLoss':dr,'loss':loss")
s=s.replace("if good(q)and q['loss']<old['loss']-1e-7:","if good(q)and not any(row['unresolvedRaySigns'] for row in q['symmetricDepth'])and q['loss']<old['loss']-1e-7 and all(q['symmetricDepth'][i]['severitySquared']<=old['symmetricDepth'][i]['severitySquared'] for i in range(2)):")
s=s.replace("for _ in range(12):","for _ in range(5):")
s=s.replace("time.time()-ts>300","time.time()-ts>540")
s=s.replace("print(label,it,'alpha',alpha,'contact',","print(label,it,'alpha',alpha,'depth',q['symmetricDepth'],'contact',")
exec(compile(s,'symdepth-native','exec'))
