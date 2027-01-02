"""For zero fixed-contact candidate seams, test the mathematical global
strong-monotone reference on exact occupied boundary nodes and inherited
static raw anchors. A rational relaxed matrix dual below .005 excludes
that seam's single-reference chart; positive screens are necessary only.
"""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,itertools,time
from scipy.optimize import linprog,minimize
from scipy.spatial.transform import Rotation
src=Path('research/20270102-2000/seam-location-search2000.py').read_text();exec(src[:src.index('# Every box')])
search=json.load(open(O/'seam-location-search2000.json'));boxes=[r for r in search['boxes']if not r['intersecting']and not r['boundaryNodeConflicts']and not r['overlapMaterialCells']];boxes.sort(key=lambda r:r['materialCells']+r['emptyCells'])
raw=np.fromfile('../grid1830/serratus/rawAtlas.bin','<f8').reshape(-1,3);proxy=np.fromfile('../grid1830/serratus/proxyStatic.bin','u1').astype(bool);raw=raw[proxy];scale=Q(111,20000)
rawmm=np.c_[-(raw[:,0]+14),1.7/float(scale)+raw[:,2]-1341,raw[:,1]+72+.08/float(scale)]
def canon(v):
 x,y,z=[Q(float(a))for a in v];return (-(x+14),Q(17,10)/scale+z-1341,y+72+Q(2,25)/scale)
def anchors(a,b):
 l=np.array([int((Q(v)-origin[k])/h)for k,v in enumerate(a)]);r=np.array([int((Q(v)-origin[k])/h)for k,v in enumerate(b)]);_,fa=boundary(D,l,r);_,fb=boundary(S,l,r);nd=sorted(set(itertools.chain(*fa)));ns=sorted(set(itertools.chain(*fb)))
 X=[source(i)for i in nd+ns];Y=[target(0,i)for i in nd]+[target(1,i)for i in ns]
 sel=((rawmm>=np.array(a)-1e-8)&(rawmm<=np.array(b)+1e-8)).all(1)
 c0=[canon(v)for v in raw[sel]];c0=[v for v in c0 if all(Q(x)<=t<=Q(y)for x,y,t in zip(a,b,v))];X+=c0;Y+=c0
 return X,Y,len(nd),len(ns),len(c0)
results=json.load(open(O/'seam-reference-screen2000.json'))['results'];seen={r['box']for r in results};boxes=[r for r in boxes if r['box']not in seen]
for box in boxes:
 ts=time.time();X,Y,nd,ns,ns0=anchors(box['lo'],box['hi']);xn=np.array([[float(v)for v in a]for a in X]);yn=np.array([[float(v)for v in a]for a in Y]);i,j=np.triu_indices(len(X),1);xx=xn[i]-xn[j];yy=yn[i]-yn[j];d=np.sum(xx*xx,1);sel=d>1e-18;i=i[sel];j=j[sel];xx=xx[sel];yy=yy[sel];d=np.sqrt(d[sel]);xx/=d[:,None];yy/=d[:,None]
 def rows(k):return np.c_[(-yy[k,:,None]*xx[k,None,:]).reshape(-1,9),np.ones(len(k))]
 def values(M):return np.sum((xx@M.T)*yy,1)
 selected=np.unique(np.linspace(0,len(i)-1,200,dtype=int));history=[]
 for it in range(16):
  sol=linprog(np.r_[np.zeros(9),-1.],A_ub=rows(selected),b_ub=np.zeros(len(selected)),bounds=[(-1,1)]*9+[(None,None)],method='highs');assert sol.success
  v=values(sol.x[:9].reshape(3,3));history.append(dict(it=it,upper=float(sol.x[-1]),globalMin=float(v.min()),cuts=len(selected)))
  if sol.x[-1]<.005-1e-6 or v.min()>=sol.x[-1]-1e-7:break
  selected=np.union1d(selected,np.argpartition(v,160)[:160])
 lam=-sol.ineqlin.marginals;use=np.flatnonzero(lam>1e-10);coeff=[Q(0)]*9;total=Q(0);witness=[]
 for idx in use:
  k=selected[idx];a,b=int(i[k]),int(j[k]);dx=[u-v for u,v in zip(X[a],X[b])];dy=[u-v for u,v in zip(Y[a],Y[b])];den=sum(x*x for x in dx);w=Q(float(lam[idx]));total+=w
  c=[dy[u]*dx[v]/den for u in range(3)for v in range(3)];coeff=[x+w*y for x,y in zip(coeff,c)];witness.append(dict(a=a,b=b,weight=str(w),sourceA=[str(v)for v in X[a]],sourceB=[str(v)for v in X[b]],targetA=[str(v)for v in Y[a]],targetB=[str(v)for v in Y[b]]))
 upper=sum(abs(x)for x in coeff)/total
 r=dict(box=box['box'],lo=box['lo'],hi=box['hi'],deltoidBoundaryNodes=nd,serratusBoundaryNodes=ns,staticRaw=ns0,anchors=len(X),pairs=len(i),relaxedUpper=float(sol.x[-1]),exactUpper=str(upper),exactUpperFloat=float(upper),provesNoSingleRotation=upper<Q(1,200),history=history,witness=witness,releaseReady=False)
 if not r['provesNoSingleRotation']:
  M=sol.x[:9].reshape(3,3);U,_,V=np.linalg.svd(M);P0=U@V
  if np.linalg.det(P0)<0:U[:,-1]*=-1;P0=U@V
  v=Rotation.from_matrix(P0).as_rotvec();best=-1e9;vbest=None
  for it in range(12):
   vv=values(Rotation.from_rotvec(v).as_matrix());selected=np.union1d(selected,np.argpartition(vv,160)[:160])
   def con(u):return np.sum((xx[selected]@Rotation.from_rotvec(u[:3]).as_matrix().T)*yy[selected],axis=1)-u[3]
   op=minimize(lambda u:-u[3],np.r_[v,float(vv.min())],method='SLSQP',constraints={'type':'ineq','fun':con},bounds=[(-np.pi,np.pi)]*3+[(-2,2)],options={'maxiter':100,'ftol':1e-10});v=op.x[:3];val=float(values(Rotation.from_rotvec(v).as_matrix()).min())
   if val>best:best=val;vbest=v.tolist()
   if op.x[3]-val<1e-6:break
  r.update(properRotationMin=best,properRotation=vbest)
 print('box',r['box'],'anchors',len(X),'upper',float(upper),'rotation',r.get('properRotationMin'),'secs',round(time.time()-ts,1),flush=True);results.append(r)
 (O/'seam-reference-screen2000.json').write_text(json.dumps(dict(scope=__doc__,results=results,releaseReady=False),indent=2)+'\n')
 # Stop after first proper positive candidate; next must exact verify
 # occupancy/trace/lattice and full local field, not another broad sweep.
 if len(results)>=5:break
