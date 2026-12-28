"""Strict source-relative p53 posterior-deltoid local scalar transport.
Only moves free vertices toward the alternative bone-anchored linear field;
preserves source faces and fixed points. Joint area/edge and sampled moving
bone non-worsening, exact Float32 re-evaluation; no clinical or release claims."""
from pathlib import Path as P
import vtk,time,sys
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,vstack,hstack,csr_matrix
# Reuse exactly our already executed source/rig and geometry helpers.
base=P('recovery1229-0430/p53_post_blend0430.py').read_text();exec(compile(base[:base.index('results=[]')],'verified helper definitions','exec'))
OUT=Path('recovery1229-0500/p53-true-coherent4');OUT.mkdir(exist_ok=True);AT=Path('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
class Bone:
 def __init__(self,id,file,rig):
  reader=vtk.vtkSTLReader();reader.SetFileName(str(AT/file));reader.Update();poly=vtk.vtkPolyData();poly.DeepCopy(reader.GetOutput());xyz=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(xyz[:,0]+14),1.70/s+xyz[:,2]-1341,xyz[:,1]+72+.08/s];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));poly.SetPoints(pts)
  self.poly=poly;self.d=vtk.vtkImplicitPolyDataDistance();self.d.SetInput(poly);self.id=id;self.rot=Rotation.from_quat(rig['q']);self.p=np.array(rig['p'])/s;self.rest=np.array(rig['rest'])/s;self.lo=v.min(0);self.hi=v.max(0)
 def back(self,z):return self.rot.inv().apply(z-self.p)+self.rest
 def signed(self,z,pose=True,margin=0):
  z=self.back(z)if pose else z;d=N(np.maximum(np.maximum(self.lo-z,z-self.hi),0));ix=np.flatnonzero(d<=margin)
  for i in ix:d[i]=self.d.EvaluateFunction(z[i])
  return d
 def grad(self,z):
  y=self.back(z);g=np.zeros((len(z),3))
  for i,p in enumerate(y):v=[0.,0.,0.];self.d.EvaluateGradient(p,v);g[i]=v
  return self.rot.apply(g)
def mat(idx,coef,rhs,n):
 m=np.asarray(idx);a=np.asarray(coef);r=np.asarray(rhs);assert m.shape==a.shape and m.ndim==2 and len(r)==len(m)
 ok=m>=0;rr=np.broadcast_to(np.arange(len(m))[:,None],m.shape)[ok]
 return coo_matrix((a[ok],(rr,m[ok])),shape=(len(m),n)).tocsr(),r
results=[]
for e in [101]:
 pose=next(a for a in R['source'] if a['elev']==e);meta=pose['meta'];id='v60DeltPost';r=next(a for a in pose['rows'] if a['id']==id);at=next(a for a in A['rows'] if a['elev']==e and a['id']==id)
 xu=read(r,'rest','<f4').reshape(-1,3).astype(float);yu=read(r,'positions','<f4').reshape(-1,3).astype(float);F=read(r,'faces','<u4').reshape(-1,3).astype(int);w=read(r,'weights','<f4').astype(float);pin=(w==0)|(w==1);a=meta['bones']['scapula'];b=meta['bones']['humerus']
 X=xu/s;Y=yu/s;lin=((1-w[:,None])*rigid(xu,a)+w[:,None]*rigid(xu,b));V=contact(xu,lin,w,b)/s;D=V-Y;D[pin]=0;assert N((lin-yu)[pin]).max()/s<.0001
 F0=N(area(X,F));E=edges(F);L=N(X[E[:,1]]-X[E[:,0]]);ar=areaR(Y,F,F0);er=edgeR(Y,E,L);EA=excess(ar);EE=excess(er);n0=area(Y,F)
 FF=np.array(at['outer']['faceIndices']);VF=np.array(at['visible']['faceIndices']);target=np.unique(F[FF[(ar[FF]<.5)|(ar[FF]>2)]]);assert not pin[target].any()
 G=coo_matrix((np.r_[L,L],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X))).tocsr()
 bones={k:Bone(k,f,meta['bones'][k])for k,f in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
 cam=meta['camera'];Q=np.array(meta['pv']).reshape(4,4);tv=np.arange(len(Y));Yp=proj(Y*s,Q,cam['w'],cam['h']);beforeExtent=float(Yp[tv,0].min());tip=tv[Yp[tv,0]<=beforeExtent+2.];priorFF=FF.copy();FF=np.union1d(FF,np.flatnonzero(np.isin(F,tip).any(1)));xaxis=np.array([np.cos(cam['yaw']),0.,-np.sin(cam['yaw'])])
 extreme=tv[(Yp[tv,0]<=beforeExtent+2.)&~pin[tv]];dist=dijkstra(G,indices=extreme,min_only=True)
 originalD=D.copy();oldLength=N(D);mean=originalD[extreme].mean(0);mean/=N(mean);unit=originalD/np.maximum(oldLength[:,None],1e-20)
 # Only within the near-tip material patch use the common bone-transport direction.
 # Smoothly transition to each original bone direction; do not flip or modify pins.
 mix=1-smooth((dist-4.)/12.);newUnit=mix[:,None]*mean+(1-mix[:,None])*unit;newUnit/=np.maximum(N(newUnit)[:,None],1e-20)
 ang=np.einsum('ij,ij->i',newUnit,unit);newUnit[ang<np.cos(np.deg2rad(20))]=unit[ang<np.cos(np.deg2rad(20))]
 D=newUnit*18.;D[pin| (oldLength<1e-6)]=0
 print('coherent source',e,'extreme',extreme.tolist(),'direction',mean.tolist(),flush=True)
 # Exact source-relative separating axes for the previously discovered new self pairs.
 ns={};pr=Path('user-review-1222/2230/original-guards/linear_swept_separation.py');exec(compile(pr.read_text().replace('from rtree.index import Index,Property',''),str(pr),'exec'),ns)
 failed=json.loads(Path('recovery1229-0430/p53-lp/pair-screen.json').read_text());prior=set();shared=set()
 failed['rows']+=json.loads(Path('recovery1229-0430/p53-lp2/pair-screen.json').read_text())['rows']
 for name in ['true-tip-lp','true-coherent','true-coherent2','true-coherent3']:
  failed['rows']+=json.loads(Path(f'recovery1229-0500/p53-{name}/pair-screen.json').read_text())['rows']
 for z in failed['rows']:
  if z['elev']!=e:continue
  for rr in z['rows']:
   if rr['id']=='self-nonadjacent':
    prior|={tuple(x)for x in rr.get('addedPairs',[])+rr.get('newUnresolvedPairs',[])}
   elif rr['id'].startswith('self-shared'):
    shared|={tuple(x)for x in rr.get('newUnresolvedPairs',[])}
 # Keep exact shared-vertex separation planes, rather than freezing the silhouette
 # vertices themselves. This is the same signed-ray construction as the independent
 # certificate; edge-sharing or already unresolved source cases stay frozen.
 from itertools import combinations
 freeze=set();sharedSafe=[]
 for i,j in sorted(shared):
  si=np.intersect1d(F[i],F[j])
  if len(si)!=1:
   freeze.update(int(x) for x in F[[i,j]].ravel());continue
  k=int(si[0]);AA=np.setdiff1d(F[i],si);BB=np.setdiff1d(F[j],si);rays=np.r_[Y[k]-Y[AA],Y[BB]-Y[k]];u=rays/np.maximum(N(rays)[:,None],1e-20)
  dirs=np.r_[u,u.sum(0)[None],np.array([u[a]+u[b]for a,b in combinations(range(4),2)]),np.array([np.cross(u[b]-u[a],u[c]-u[a])for a,b,c in combinations(range(4),3)])]
  dirs=np.r_[dirs,-dirs];dirs=dirs/np.maximum(N(dirs)[:,None],1e-20);g=(rays@dirs.T).min(0);ix=int(g.argmax());gap=float(g[ix])
  if gap<=1e-8:
   freeze.update(int(x) for x in F[[i,j]].ravel());continue
  n=dirs[ix];margin=min(1e-5,gap*.5)
  for vi in AA:sharedSafe.append((int(vi),k,n,-1.,margin))
  for vi in BB:sharedSafe.append((int(vi),k,n,1.,margin))
 print('shared ray cuts',len(sharedSafe),'source unresolved freeze',len(freeze),flush=True)
 safe=[]
 for i,j in sorted(prior):
  ta=Y[F[i]][None];tb=Y[F[j]][None];axes,valid=ns['axes_at'](ta,tb);g,h=ns['oriented_gaps'](ta,tb,axes);vals=np.where(valid,np.maximum(g,h),-np.inf);k=vals.argmax(1)[0];gap=float(vals[0,k])
  if not np.isfinite(gap) or gap<=ns['EPS']:
   freeze.update(int(x)for x in F[[i,j]].ravel());continue
  n=axes[0,k]*(1 if g[0,k]>=h[0,k]else -1.);margin=min(1e-5,gap*.5);safe.append((i,j,n,margin))
 print('PAIR CUTS',len(prior),len(shared),len(safe),'frozen',len(freeze),flush=True)
 freeze=np.array(sorted(freeze),int)
 allrec=[];best=None
 for radius,maxMove,reg in [(24,7,.02),(28,8,.02),(35,10,.02)]:
  ids=np.setdiff1d(np.flatnonzero((dist<=radius)&~pin&(N(D)>1e-8)),freeze);nv=len(ids);vm=np.full(len(X),-1,int);vm[ids]=np.arange(nv);fi=np.flatnonzero((vm[F]>=0).any(1));ei=np.flatnonzero((vm[E]>=0).any(1));Fr=F[fi];Er=E[ei];Frvm=vm[Fr];Ervm=vm[Er]
  # Full set of vertices, affected edge midpoints and face centroids, plus target sub-face samples.
  bar=np.array([[i/4,j/4,1-(i+j)/4]for i in range(5)for j in range(5-i)])
  sid=np.r_[np.c_[ids,ids,ids],np.c_[Er,Er[:,0]],Fr,np.repeat(F[FF],len(bar),axis=0)];sb=np.r_[np.c_[np.ones(len(ids)),np.zeros((len(ids),2))],np.c_[np.full((len(Er),2),.5),np.zeros(len(Er))],np.full((len(Fr),3),1/3),np.tile(bar,(len(FF),1))]
  svm=vm[sid];sample=lambda z:(z[sid]*sb[:,:,None]).sum(1);S=sample(X);old=sample(Y);bound={};baseline={}
  for k,B in bones.items():
   sr=np.maximum(-B.signed(S,False),0);d=B.signed(old,True,maxMove+1);baseline[k]=np.maximum(-d,0)-sr;bound[k]=(sr,np.maximum(baseline[k],.1)+sr)
  def evaluate(z,label,checkBone=True):
   q=(z*s).astype('<f4').astype(float)/s;q[pin]=Y[pin];rr=areaR(q,F,F0);ee=edgeR(q,E,L);ad=excess(rr);ed=excess(ee);dif=q-Y
   record={'label':label,'areaBad':int((ad>0).sum()),'edgeBad':int((ed>0).sum()),'areaWorse':int((ad>EA+1e-5).sum()),'edgeWorse':int((ed>EE+1e-5).sum()),'newArea':int(((ad>0)&(EA==0)).sum()),'newEdge':int(((ed>0)&(EE==0)).sum()),'invertedVsStock':int((np.einsum('ij,ij->i',area(q,F),n0)<0).sum()),'outerAreaBad':int((ad[FF]>0).sum()),'outerAreaExcess':float(ad[FF].sum()),'priorSampleOuterAreaExcess':float(ad[priorFF].sum()),'targetExtentPx':float(proj(q*s,Q,cam['w'],cam['h'])[tv,0].min()-beforeExtent),'moved':int((N(dif)>1e-9).sum()),'maxMoveMm':float(N(dif).max()),'fixedErrorMm':float(N(dif[pin]).max()),'bone':{}}
   record['shapePass']=not any(record[k]for k in ['areaWorse','edgeWorse','newArea','newEdge','invertedVsStock'])
   if checkBone and record['shapePass']:
    now=sample(q)
    for k,B in bones.items():
     sr,allow=bound[k];new=np.maximum(-B.signed(now),0)-sr;old=baseline[k];record['bone'][k]={'new':int(((new>.1)&(old<=.1)).sum()),'worse':int((new>np.maximum(.1,old)+1e-6).sum()),'maxAdditional':float(new.max())}
   record['pass']=record['shapePass'] and len(record['bone'])==3 and all(not x['new'] and not x['worse'] for x in record['bone'].values())
   return record,q
  def constraints(lam):
   q=Y.copy();q[ids]+=lam[:,None]*D[ids];u=q[Fr[:,1]]-q[Fr[:,0]];v=q[Fr[:,2]]-q[Fr[:,0]];cr=np.cross(u,v);l=N(cr);n=cr/np.maximum(l[:,None],1e-20);ratio=l/F0[fi];g1=np.cross(v,n)/F0[fi,None];g2=np.cross(n,u)/F0[fi,None];g=np.stack([-g1-g2,g1,g2],1)
   coeff=np.einsum('ijk,ijk->ij',g,D[Fr]);d=q[Er[:,1]]-q[Er[:,0]];le=N(d);re=le/L[ei];g0=d/np.maximum(le[:,None],1e-20)/L[ei,None];ge=np.stack([-g0,g0],1);ce=np.einsum('ijk,ijk->ij',ge,D[Er])
   # Relative stock band; zero stock violations must remain zero exactly.
   curFull=np.zeros(len(X));curFull[ids]=lam;af=np.sum(coeff*curFull[Fr],axis=1);ae=np.sum(ce*curFull[Er],axis=1)
   loA=np.minimum(ar[fi],.5);hiA=np.maximum(ar[fi],2);loE=np.minimum(er[ei],.5);hiE=np.maximum(er[ei],2)
   am=np.broadcast_to(.001*18/np.maximum(np.sqrt(F0[fi,None]),.10),coeff.shape);em=np.broadcast_to(.001*18/np.maximum(L[ei,None],.10),ce.shape)
   mats=[mat(Frvm,coeff+am,hiA-ratio+af,nv),mat(Frvm,-coeff+am,ratio-loA-af,nv),mat(Ervm,ce+em,hiE-re+ae,nv),mat(Ervm,-ce+em,re-loE-ae,nv)]
   # Moving exact bone STL SDF sampled at affected vertices/edges/faces; add
   # linearized planes for any point which could exceed its relative allowance.
   pos=sample(q)
   for k,B in bones.items():
    sr,allow=bound[k];sd=B.signed(pos,True,maxMove+1);ix=np.flatnonzero(sd+allow<maxMove+0.5)
    if len(ix):
     g=B.grad(pos[ix]);co=np.einsum('ij,ikj->ik',g,D[sid[ix]])*sb[ix];shift=np.sum(co*curFull[sid[ix]],axis=1)
     mats.append(mat(svm[ix],-co,sd[ix]+allow[ix]-shift,nv))
   return mats,coeff,ratio
  # Coherent scalar field; limit differences of nearby free/zero outside coefficients.
  mat0=[]
  c=np.c_[np.ones(len(Er)),-np.ones(len(Er))];dif=np.full(len(Er),.30)
  mat0.extend([mat(Ervm,c,dif,nv),mat(Ervm,-c,dif,nv)])
  if False and np.all(vm[extreme]>=0):
   # Near-tip source directions within a few degrees; share a rigid translation
   # while the surrounding free points adapt, avoiding local artificial stretching.
   cv=np.c_[np.repeat(vm[extreme[0]],len(extreme)-1),vm[extreme[1:]]];cc=np.tile([1.,-1.],(len(cv),1));rr=np.zeros(len(cv))
   if len(cv):mat0.extend([mat(cv,cc,rr,nv),mat(cv,-cc,rr,nv)])
  sf=[];sv=[];safeB=[]
  for i,j,n,margin in safe:
   for va in F[i]:
    for vb in F[j]:
     co=[float(D[va]@n),float(-D[vb]@n)];rhs=float((Y[vb]-Y[va])@n-margin);assert rhs>=-1e-8
     sf.append([vm[va],vm[vb]]);sv.append(co);safeB.append(max(rhs,0.))
  for v,k,n,sign,margin in sharedSafe:
   co=[float(-sign*D[v]@n),float(sign*D[k]@n)];rhs=float(sign*(Y[v]-Y[k])@n-margin);assert rhs>=-1e-8
   sf.append([vm[v],vm[k]]);sv.append(co);safeB.append(max(rhs,0.))
  if sf:mat0.append(mat(sf,sv,safeB,nv))
  zeros=np.zeros(nv);m0,c0,r0=constraints(zeros);obj=reg*N(D[ids]);idx=np.flatnonzero(np.isin(fi,FF)&((ar[fi]<.5)|(ar[fi]>2)))
  for k in idx:
   ii=Frvm[k];ok=ii>=0;np.add.at(obj,ii[ok],(1 if ar[fi[k]]>2 else -1)*c0[k,ok]*16/max(1,len(idx)))
  # Maximize the worst actual visible projected x shift across all outer vertices.
  # Perspective is handled exactly as an affine clip-space inequality for a fixed pixel target;
  # t is a conservative camera-right world-space displacement surrogate, validated in actual pixels.
  targetV=tv;projX=Y@xaxis;mv=float(projX[targetV].min())
  near=targetV[projX[targetV]<=mv+8.]
  print('tip IDs',tip.tolist(),'near',len(near),'in region',int((vm[near]>=0).sum()),'frozen',np.intersect1d(tip,freeze).tolist(),flush=True)
  tx=mat(vm[near,None],-(D[near]@xaxis)[:,None],projX[near]-mv,nv)
  tipA=hstack([tx[0],csr_matrix(np.ones((len(near),1)))],format='csr')
  obj=np.r_[obj,-100.]
  constraints_list=mat0+m0;bounds=[(0,min(1.,maxMove/m,oldLength[i]/m)) for i,m in zip(ids,N(D[ids]))]+[(0,4.)]
  selected=None;log=[]
  print('LP region',e,radius,maxMove,nv,len(fi),len(ei),len(sid),flush=True)
  for itr in range(16):
   U0=vstack([a for a,b in constraints_list],format='csr');U=vstack([hstack([U0,csr_matrix((U0.shape[0],1))],format='csr'),tipA],format='csr');rhs=np.concatenate([b for a,b in constraints_list]+[tx[1]]);sol=linprog(obj,A_ub=U,b_ub=rhs,bounds=bounds,method='highs',options={'time_limit':9})
   if sol.x is None:log.append({'iteration':itr,'solver':str(sol.message)});break
   lam=sol.x[:-1];print('coherent t optimum',float(sol.x[-1]),flush=True)
   for factor in [1,.75,.5,.35,.25,.1]:
    v=Y.copy();v[ids]+=factor*lam[:,None]*D[ids];q,qpos=evaluate(v,f'r{radius}-m{maxMove}-i{itr}-{factor}');q['iteration']=itr;log.append(q)
    if q['pass'] and q['targetExtentPx']>1e-4 and q['outerAreaExcess']<=float(EA[FF].sum())+1e-7 and (selected is None or q['targetExtentPx']>selected[0]['targetExtentPx']):selected=(q,qpos)
   if selected and selected[0]['maxMoveMm']>.25 and itr>=8:break
   if not np.any(lam>1e-7):break
   more,_,_=constraints(lam);constraints_list.extend(more)
  rec={'radius':radius,'maxMove':maxMove,'regionVertices':nv,'trials':log,'selected':None}
  if selected:
   bestR,bestQ=selected;pth=OUT/f'{e}-r{radius}-m{maxMove}.f32';pth.write_bytes((bestQ*s).astype('<f4').tobytes());bestR['sha']=H(pth.read_bytes());bestR['file']=pth.name;rec['selected']=bestR
   if best is None or bestR['targetExtentPx']>best[0]['targetExtentPx']:best=selected
  allrec.append(rec);print('selected',e,radius,rec['selected'],flush=True)
  (OUT/f'{e}-screen-partial.json').write_text(json.dumps(allrec,indent=2))
 results.append({'elev':e,'plane':53,'stockOuterAreaExcess':float(EA[FF].sum()),'stockOuterAreaBad':int((EA[FF]>0).sum()),'stockActualExtentPx':beforeExtent,'stockPriorSampleOuterAreaExcess':float(EA[priorFF].sum()),'trueTipIds':tip.tolist(),'sourceHashes':{k:r[k]['sha']for k in ['rest','positions','faces','weights']},'regionTrials':allrec,'best':best[0]if best else None})
 (OUT/'screen.json').write_text(json.dumps({'scope':__doc__,'rows':results,'complete':len(results)==1,'releaseReady':False},indent=2))

