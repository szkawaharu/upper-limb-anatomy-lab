"""Targeted free-point correction of actual raw bone-linear posterior candidate.
Preserve fixed groups, visible silhouette, shape and sampled relative bone nonworsening.
Research only; different corrected rest topology not yet used."""
from pathlib import Path as P
import numpy as np,json,hashlib,time
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,vstack
from scipy.sparse.csgraph import dijkstra
base=P('recovery1229-0530/fixed_contact0530.py').read_text();exec(compile(base[:base.index('rows=[]')],'verified source bone helpers','exec'))
OUT=P('recovery1229-0530/restsafe-bone-lp');OUT.mkdir(exist_ok=True)
norm=lambda x:np.linalg.norm(x,axis=-1)
def area(x,F):return np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]])
def excess(a):return np.maximum(.5-a,0)+np.maximum(a-2,0)
def edges(F):return np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def mat3(vm,coef,rhs,n,abs_coef=None,tcoef=None):
 vm=np.asarray(vm);coef=np.asarray(coef);assert coef.shape==vm.shape+(3,);m=len(vm);valid=vm>=0;idx=np.where(valid[:,:,None],3*vm[:,:,None]+np.arange(3),-1);ok=idx>=0
 row=np.broadcast_to(np.arange(m)[:,None,None],idx.shape)[ok];col=idx[ok];data=coef[ok]
 if abs_coef is not None:
  c=np.broadcast_to(abs_coef,coef.shape);row=np.r_[row,row];col=np.r_[col,col+3*n];data=np.r_[data,c[ok]]
 if tcoef is not None:row=np.r_[row,np.arange(m)];col=np.r_[col,np.full(m,6*n)];data=np.r_[data,np.broadcast_to(tcoef,(m,))]
 return coo_matrix((data,(row,col)),shape=(m,6*n+1)).tocsr(),np.asarray(rhs)
rows=[]
for e in [93]:
 pose=next(x for x in R['source']if x['elev']==e);r=next(x for x in pose['rows']if x['id']=='v60DeltPost');q=np.load(P('recovery1229-0530/link-restsafe/v60DeltPost-link.npz'));X=q['positionsMm'];F=q['faces'].astype(int);w=np.frombuffer((D/r['weights']['file']).read_bytes(),'<f4')[q['clusterIndices']];pin=(w==0)|(w==1);Y=np.fromfile(W/'restsafe-actual'/f'{e}-v60DeltPost-linear.f32','<f4').reshape(-1,3).astype(float)/s
 E=edges(F);A0=norm(area(X,F));L=norm(X[E[:,1]]-X[E[:,0]]);ar=norm(area(Y,F))/A0;er=norm(Y[E[:,1]]-Y[E[:,0]])/L;EA=excess(ar);EE=excess(er);n0=area(Y,F);bones={k:Bone(fn,pose['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
 # True visible tip must remain exact: the contact work is not allowed to reinstate flap.
 Q=np.array(pose['meta']['pv']).reshape(4,4);t=np.c_[Y*s,np.ones(len(Y))]@Q;px=(.5+.5*t[:,0]/t[:,3])*pose['meta']['camera']['w'];tip=px<=px.min()+8.
 # Humerus hotspot anchors from actual vertices/edge midpoints/face centroids.
 allsid=np.r_[np.c_[np.arange(len(X)),np.arange(len(X)),np.arange(len(X))],np.c_[E,E[:,0]],F];allb=np.r_[np.c_[np.ones(len(X)),np.zeros((len(X),2))],np.c_[np.full((len(E),2),.5),np.zeros(len(E))],np.full((len(F),3),1/3)]
 sampleAll=lambda z:(z[allsid]*allb[:,:,None]).sum(1);hb=bones['humerus'];dp=np.maximum(-hb.signed(sampleAll(Y)),0)-np.maximum(-hb.signed(sampleAll(X),False),0);pmax=float(dp.max());targets=np.unique(allsid[dp>max(.3,pmax-.9)]);G=coo_matrix((np.r_[L,L],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X))).tocsr();dist=dijkstra(G,indices=targets,min_only=True)
 # Add exact source-relative separating planes for all newly observed pairs.
 ns={};pr=P('user-review-1222/2230/original-guards/linear_swept_separation.py');exec(compile(pr.read_text().replace('from rtree.index import Index,Property',''),str(pr),'exec'),ns)
 from itertools import combinations
 prior=json.load(open(W/'restsafe-bone/receipt.json'))['rows'];non=set();shared=set();freeze=set()
 for row in prior:
  if row['elev']!=e:continue
  for z in row['pairs']:
   if z['id']=='self':non.update(tuple(x)for x in z.get('unresolvedNewPairs',[]))
   elif z['id'].startswith('shared'):shared.update(tuple(x)for x in z.get('newUnresolvedPairs',[]))
 cuts=[]
 for i,j in sorted(non):
  ta=Y[F[i]][None];tb=Y[F[j]][None];axis,valid=ns['axes_at'](ta,tb);g,h=ns['oriented_gaps'](ta,tb,axis);vv=np.where(valid,np.maximum(g,h),-np.inf);k=vv.argmax(1)[0];gap=float(vv[0,k])
  if not np.isfinite(gap)or gap<=ns['EPS']:freeze.update(F[[i,j]].ravel().tolist());continue
  n=axis[0,k]*(1 if g[0,k]>=h[0,k]else -1.);margin=min(1e-5,gap*.5)
  for a in F[i]:
   for b in F[j]:cuts.append((int(a),int(b),n,-n,float((Y[b]-Y[a])@n-margin)))
 for i,j in sorted(shared):
  si=np.intersect1d(F[i],F[j])
  if len(si)!=1:freeze.update(F[[i,j]].ravel().tolist());continue
  k=int(si[0]);A=np.setdiff1d(F[i],si);B=np.setdiff1d(F[j],si);rays=np.r_[Y[k]-Y[A],Y[B]-Y[k]];u=rays/np.maximum(norm(rays)[:,None],1e-20);dirs=np.r_[u,u.sum(0)[None],np.array([u[a]+u[b]for a,b in combinations(range(4),2)]),np.array([np.cross(u[b]-u[a],u[c]-u[a])for a,b,c in combinations(range(4),3)])];dirs=np.r_[dirs,-dirs];dirs/=np.maximum(norm(dirs)[:,None],1e-20);g=(rays@dirs.T).min(0);ii=int(g.argmax());gap=float(g[ii])
  if gap<=1e-8:freeze.update(F[[i,j]].ravel().tolist());continue
  n=dirs[ii];margin=min(1e-5,gap*.5)
  for v,sign in [(v,-1.)for v in A]+[(v,1.)for v in B]:cuts.append((int(v),k,-sign*n,sign*n,float(sign*(Y[v]-Y[k])@n-margin)))
 print('source separating cuts',e,len(non),len(shared),len(cuts),'freeze',len(freeze),flush=True)
 freeze=np.array(sorted(freeze),int)
 trial=[];best=None
 for rad,cap in [(18,1.7)]:
  ids=np.setdiff1d(np.flatnonzero((dist<=rad)&~pin&~tip),freeze);n=len(ids);vm=np.full(len(X),-1,int);vm[ids]=np.arange(n);fi=np.flatnonzero((vm[F]>=0).any(1));ei=np.flatnonzero((vm[E]>=0).any(1));Fr=F[fi];Er=E[ei];Frvm=vm[Fr];Ervm=vm[Er]
  # affected sample points and dense subfaces for all baseline hotspots
  bar=np.array([[i/4,j/4,1-(i+j)/4]for i in range(5)for j in range(5-i)])
  HF=np.flatnonzero((dist[F].min(1)<=rad+1)&(norm(area(Y,F))>0))
  sid=np.r_[allsid[(vm[allsid]>=0).any(1)],np.repeat(F[HF],len(bar),axis=0)];sb=np.r_[allb[(vm[allsid]>=0).any(1)],np.tile(bar,(len(HF),1))];svm=vm[sid];sample=lambda z:(z[sid]*sb[:,:,None]).sum(1);S=sample(X);Ysample=sample(Y);basePen={};allow={}
  for k,B in bones.items():
   sr=np.maximum(-B.signed(S,False),0);old=np.maximum(-B.signed(Ysample),0)-sr;basePen[k]=(sr,old);allow[k]=sr+np.maximum(old,.1)
  targetmax=max(pmax,float(basePen['humerus'][1].max()))
  def evaluate(z,label):
   P0=(z*s).astype('<f4').astype(float)/s;P0[pin|tip]=Y[pin|tip];a=norm(area(P0,F))/A0;ee=norm(P0[E[:,1]]-P0[E[:,0]])/L;ad=excess(a);ed=excess(ee);rec={'label':label,'areaWorse':int((ad>EA+1e-5).sum()),'newArea':int(((ad>0)&(EA==0)).sum()),'edgeWorse':int((ed>EE+1e-5).sum()),'newEdge':int(((ed>0)&(EE==0)).sum()),'inverted':int((np.einsum('ij,ij->i',area(P0,F),n0)<0).sum()),'shapeAreaBad':int((ad>0).sum()),'shapeEdgeBad':int((ed>0).sum()),'maxMoveMm':float(norm(P0-Y).max()),'moved':int((P0!=Y).any(1).sum()),'bone':{}}
   rec['shapePass']=not any(rec[k]for k in ('areaWorse','newArea','edgeWorse','newEdge','inverted'))
   if rec['shapePass']:
    z=sample(P0)
    for k,B in bones.items():
     sr,old=basePen[k];new=np.maximum(-B.signed(z),0)-sr;rec['bone'][k]={'new':int(((new>.1)&(old<=.1)).sum()),'worse':int((new>np.maximum(.1,old)+1e-6).sum()),'maxBefore':float(old.max()),'maxAfter':float(new.max())}
   rec['pass']=rec['shapePass'] and len(rec['bone'])==3 and all(x['new']==0 and x['worse']==0 for x in rec['bone'].values());return rec,P0
  def constraints(dx):
   z=Y.copy();z[ids]+=dx;u=z[Fr[:,1]]-z[Fr[:,0]];v=z[Fr[:,2]]-z[Fr[:,0]];cr=np.cross(u,v);a=norm(cr);nrm=cr/np.maximum(a[:,None],1e-20);ratio=a/A0[fi];g1=np.cross(v,nrm)/A0[fi,None];g2=np.cross(nrm,u)/A0[fi,None];g=np.stack([-g1-g2,g1,g2],1)
   d=z[Er[:,1]]-z[Er[:,0]];l=norm(d);re=l/L[ei];g0=d/np.maximum(l[:,None],1e-20)/L[ei,None];ge=np.stack([-g0,g0],1)
   allD=np.zeros_like(Y);allD[ids]=dx;af=(g*allD[Fr]).sum((1,2));ae=(ge*allD[Er]).sum((1,2));am=.0002/np.maximum(np.sqrt(A0[fi,None,None]),.12);em=.0002/np.maximum(L[ei,None,None],.12)
   mats=[mat3(Frvm,g,np.maximum(ar[fi],2)-ratio+af,n,am),mat3(Frvm,-g,ratio-np.minimum(ar[fi],.5)-af,n,am),mat3(Ervm,ge,np.maximum(er[ei],2)-re+ae,n,em),mat3(Ervm,-ge,re-np.minimum(er[ei],.5)-ae,n,em)]
   zsample=sample(z)
   for k,B in bones.items():
    sd=B.signed(zsample,True,cap+1);ok=np.flatnonzero(sd+allow[k]<=cap*2+1)
    if len(ok):
     g=B.grad(zsample[ok]);coef=g[:,None,:]*sb[ok,:,None];shift=(coef*allD[sid[ok]]).sum((1,2));mats.append(mat3(svm[ok],-coef,sd[ok]+allow[k][ok]-shift,n))
     if k=='humerus':
      sr,old=basePen[k];oi=ok[old[ok]>=targetmax-1.5];g=B.grad(zsample[oi]);coef=g[:,None,:]*sb[oi,:,None];shift=(coef*allD[sid[oi]]).sum((1,2));mats.append(mat3(svm[oi],-coef,sd[oi]+sr[oi]+targetmax-shift,n,tcoef=1))
   return mats
  # absolute displacement auxiliary variables, positive L1 regularization and smooth transition.
  grid=np.arange(3*n);m0=coo_matrix((np.r_[np.ones(3*n),-np.ones(3*n),-np.ones(6*n)],(np.r_[grid,grid+3*n,grid,grid+3*n],np.r_[grid,grid,grid+3*n,grid+3*n])),shape=(6*n,6*n+1)).tocsr();constant=[(m0,np.zeros(6*n))]
  for k in range(3):
   c=np.zeros((len(Er),2,3));c[:,0,k]=1;c[:,1,k]=-1;tol=np.maximum(.12,.35*L[ei]);constant.extend([mat3(Ervm,c,tol,n),mat3(Ervm,-c,tol,n)])
  if cuts:
   cv=np.array([[vm[a],vm[b]]for a,b,_,_,_ in cuts]);cc=np.array([[u,v]for _,_,u,v,_ in cuts]);cr=np.array([r for *_,r in cuts]);assert cr.min()>-1e-8;constant.append(mat3(cv,cc,np.maximum(cr,0),n))
  obj=np.r_[np.zeros(3*n),np.full(3*n,.015),-100.];bounds=[(-cap/np.sqrt(3),cap/np.sqrt(3))]*(3*n)+[(0,cap/np.sqrt(3))]*(3*n)+[(0,min(1.5,targetmax-.1))]
  cons=constant+constraints(np.zeros((n,3)));selected=None;log=[];print('region',e,rad,'n',n,'samples',len(sid),'max',targetmax,flush=True)
  for it in range(9):
   A=vstack([a for a,b in cons],format='csr');b=np.concatenate([b for a,b in cons]);sol=linprog(obj,A_ub=A,b_ub=b,bounds=bounds,method='highs',options={'time_limit':10})
   if sol.x is None:log.append({'solver':str(sol.message),'it':it});break
   dx=sol.x[:3*n].reshape(-1,3);print('optimum',e,rad,it,sol.x[-1],flush=True)
   for f in [1,.75,.5,.25,.1]:
    z=Y.copy();z[ids]+=f*dx;a,p=evaluate(z,f'{rad}-{it}-{f}');log.append(a)
    if a['pass'] and a['bone']['humerus']['maxAfter']<a['bone']['humerus']['maxBefore']-.005 and (selected is None or a['bone']['humerus']['maxAfter']<selected[0]['bone']['humerus']['maxAfter']):selected=(a,p)
   if selected and it>=3:break
   cons.extend(constraints(dx))
  rec={'radius':rad,'cap':cap,'trials':log,'selected':None}
  if selected:
   a,p=selected;file=OUT/f'{e}-r{rad}.f32';file.write_bytes((p*s).astype('<f4').tobytes());a['sha']=H(file.read_bytes());a['file']=file.name;rec['selected']=a
   if best is None or a['bone']['humerus']['maxAfter']<best['bone']['humerus']['maxAfter']:best=a
  trial.append(rec);print('selected',e,rad,rec['selected'],flush=True)
 rows.append({'elev':e,'baseActualSha':H((W/'restsafe-actual'/f'{e}-v60DeltPost-linear.f32').read_bytes()),'targetMaxBaseline':pmax,'rows':trial,'best':best});(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':len(rows)==1,'releaseReady':False},indent=2))
