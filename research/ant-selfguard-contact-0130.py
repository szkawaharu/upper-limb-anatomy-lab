"""Research: freeze residual exact-shape free cohorts and successive exact rounded-shape cuts for joint local source-relative anterior-deltoid correction to the
exact 90-degree middle/posterior native shapes. Preserve all original exact
owner supports. Conservative linear guards plus independent shape, sampled
bone, self and all 16 other-muscle nonworsening. No continuous or release claim."""
from pathlib import Path as P
import sys,json,hashlib,struct,time,base64,zlib
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix,hstack,vstack,eye
from scipy.sparse.csgraph import dijkstra
from scipy.optimize import linprog
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
# Exact source and endpoint recovery from prior actual artifact, no cloud dependency.
code=P('research/contact-context-0130.py').read_text();exec(compile(code[:code.index("for n,m in [('v58Levator'")],"exact 90 inputs","exec"))
from linear_swept_separation import axes_at,oriented_gaps
from linear_shared_feature import certify_shared
A=P('/tmp/upper-limb-atlas');W=P('test-results/v077-ant-selfguard-contact-0130');W.mkdir(parents=True,exist_ok=True)
class Bone:
 def __init__(self,id,file,rig):
  reader=vtk.vtkSTLReader();reader.SetFileName(str(A/file));reader.Update();poly=vtk.vtkPolyData();poly.DeepCopy(reader.GetOutput());xyz=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(xyz[:,0]+14),1.70/s+xyz[:,2]-1341,xyz[:,1]+72+.08/s];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));poly.SetPoints(pts)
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

target='v60DeltAnt';X,F,Q,pin=regs[target];Q=Q.copy();free=~pin
B0=(Q*s).astype('<f4');assert H(B0.tobytes())==next(x for x in pose['rows']if x['id']==target)['positions']['sha']
opp={k:regs[k]for k in ['v60DeltMid','v60DeltPost']};bones={k:Bone(k,f,pinmeta)for (k,f),pinmeta in zip([('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')],[pose['bones']['scapula'],pose['bones']['humerus'],pose['bones']['clavicle']])}
# Same exact SAT/VTK diagnostic, first surface subset and stable global IDs.
def broad(a,F0,b,G,ids,expand=0.):
 T=a[F0[ids]];U=b[G];lo=U.min(1);hi=U.max(1);p=Property();p.dimension=3
 idx=Index(((i,tuple(np.r_[v,w]),None)for i,(v,w)in enumerate(zip(lo,hi))),properties=p);al=T.min(1);ah=T.max(1);lo0=lo.min(0);hi0=hi.max(0);ij=[]
 for i,(v,w)in enumerate(zip(al,ah)):
  if np.any(w<lo0-EPS-expand) or np.any(v>hi0+EPS+expand):continue
  ij.extend((int(ids[i]),j)for j in idx.intersection(tuple(np.r_[v-EPS-expand,w+EPS+expand])))
 return np.asarray(ij,int).reshape(-1,2)
def hits(a,F0,b,G,ids,selfcheck=False):
 full=broad(a,F0,b,G,ids)
 if selfcheck and len(full):
  full=np.unique(np.sort(full,axis=1),axis=0);full=full[full[:,0]!=full[:,1]];full=full[~(F0[full[:,0],:,None]==G[full[:,1],None,:]).any((1,2))]
 out=set();un=set()
 for st in range(0,len(full),4096):
  z=full[st:st+4096];ta=a[F0[z[:,0]]];tb=b[G[z[:,1]]];r,_=certify_batch(ta,ta,tb,tb,max_depth=0)
  for i,j in z[list(r.keys())]:
   p=(int(i),int(j))
   if vtk.vtkTriangle.TrianglesIntersect(*a[F0[i]].tolist(),*b[G[j]].tolist()):out.add(p)
   else:un.add(p)
 return out,un
allfaces=np.arange(len(F));initial={}
for k,(Y,G,U,_)in opp.items():
 a,ua=hits(X,F,Y,G,allfaces);b,ub=hits(Q,F,U,G,allfaces);initial[k]=sorted(b-a)
assert [len(initial[k])for k in opp]==[729,608],[(k,len(initial[k]))for k in opp]
core=np.unique(F[np.array([i for v in initial.values()for i,j in v])].ravel());assert not pin[core].any()
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);assert L.min()>0
EE=np.r_[E,E[:,::-1]];ii,jj=EE.T;g=coo_matrix((N(X[ii]-X[jj]),(ii,jj)),shape=(len(X),len(X))).tocsr();dist=dijkstra(g,directed=False,indices=core,min_only=True)
area=lambda y:np.cross(y[F[:,1]]-y[F[:,0]],y[F[:,2]]-y[F[:,0]]);Ar=N(area(X));assert Ar.min()>0
center=X.mean(0)
def vol(y):
 t=y-center;return float(np.einsum('ij,ij->i',t[F[:,0]],np.cross(t[F[:,1]],t[F[:,2]])).sum()/6)
V=vol(X);baseVol=vol(Q)/V;ab=N(area(Q))/Ar;eb=N(Q[E[:,1]]-Q[E[:,0]])/L;deficit=lambda a:np.maximum(.5-a,0)+np.maximum(a-2,0)
def shape(y):
 a=N(area(y))/Ar;e=N(y[E[:,1]]-y[E[:,0]])/L;n=area(y);n0=area(Q);co=np.einsum('ij,ij->i',n,n0)/np.maximum(N(n)*N(n0),1e-20)
 return {'areaNew':int(((deficit(ab)==0)&(deficit(a)>0)).sum()),'areaWorse':int((deficit(a)>deficit(ab)+1e-5).sum()),'edgeNew':int(((deficit(eb)==0)&(deficit(e)>0)).sum()),'edgeWorse':int((deficit(e)>deficit(eb)+1e-5).sum()),'areaBad':int((deficit(a)>0).sum()),'edgeBad':int((deficit(e)>0).sum()),'volumeRatio':vol(y)/V,'baseVolumeRatio':baseVol,'negativeNormals':int((co<=0).sum()),'minimumCos':float(co.min()),'pinExact':bool(np.array_equal((y*s).astype('<f4')[pin],B0[pin]))}
sid=np.r_[np.tile(np.arange(len(X))[:,None],(1,3)),F,np.c_[E,E[:,0]]];sb=np.r_[np.tile([1.,0.,0.],(len(X),1)),np.full((len(F),3),1/3),np.tile([.5,.5,0.],(len(E),1))];sample=lambda q:(q[sid]*sb[:,:,None]).sum(1)
src=sample(X);baseSamples=sample(Q);srcD={k:np.maximum(-b.signed(src,False),0)for k,b in bones.items()};baseD={k:np.maximum(-b.signed(baseSamples),0)-srcD[k]for k,b in bones.items()}
from collections import defaultdict
inc=defaultdict(list)
for i,f in enumerate(F):
 for v in f:inc[int(v)].append(i)
def axis_choice(a,b):
 ax,ok=axes_at(a[None],b[None]);lo,hi=oriented_gaps(a[None],b[None],ax);val=np.r_[np.where(ok[0],lo[0],-np.inf),np.where(ok[0],hi[0],-np.inf)];i=int(val.argmax());return ax[0,i%ax.shape[1]]*(1 if i<ax.shape[1]else -1),float(val[i])
def proposed(i,j,Y,G,U):
 a=F[i];b=G[j];A0=X[a];B0=Y[b];A=Q[a];B=U[b];direct,dg=axis_choice(A,B);old,og=axis_choice(A0,B0)
 u=np.r_[A0,B0];v=np.r_[A,B];u=u-u.mean(0);v=v-v.mean(0);uu,_,vv=np.linalg.svd(v.T@u);uu[:,2]*=np.linalg.det(uu@vv);q=(uu@vv)@old
 q=q if np.min(B@q)-np.max(A@q)>=np.min(A@q)-np.max(B@q) else -q
 return max([direct,q],key=lambda z:np.min(B@z)-np.max(A@z))
def evaluate(radius,trust):
 active=free&(dist<=radius);vi=np.flatnonzero(active);m=np.full(len(X),-1,int);m[vi]=np.arange(len(vi));nn=3*len(vi);fi=np.flatnonzero(active[F].any(1));ei=np.flatnonzero(active[E].any(1));FF=F[fi];EF=E[ei];AA=Ar[fi];LL=L[ei];sampleIds=np.flatnonzero(active[sid].any(1));print('ANT_REGION',radius,trust,len(vi),len(fi),len(sampleIds),flush=True)
 def mat(ind,val):
  n=len(ind);I=[];J=[];VV=[]
  for k in range(ind.shape[1]):
   j=m[ind[:,k]];ok=j>=0
   for a in range(3):I.extend(np.flatnonzero(ok));J.extend(3*j[ok]+a);VV.extend(val[ok,k,a])
  return coo_matrix((VV,(I,J)),shape=(n,nn)).tocsr()
 # Conservative shape and source-relative bone sample constraints.
 tri=Q[FF];a=tri[:,1]-tri[:,0];b=tri[:,2]-tri[:,0];cr=np.cross(a,b);cn=N(cr);nr=cr/np.maximum(cn[:,None],1e-20);rat=cn/AA;g1=np.cross(b,nr)/AA[:,None];g2=np.cross(nr,a)/AA[:,None];MA=mat(FF,np.stack([-g1-g2,g1,g2],1))
 dis=Q[EF[:,1]]-Q[EF[:,0]];ln=N(dis);er=ln/LL;dr=dis/np.maximum(ln[:,None],1e-20)/LL[:,None];ME=mat(EF,np.stack([-dr,dr],1))
 M=[MA,-MA,ME,-ME];rhs=[np.maximum(1.9998,ab[fi])-rat,rat-np.minimum(.5002,ab[fi]),np.maximum(1.9998,eb[ei])-er,er-np.minimum(.5002,eb[ei])]
 for k,bb in bones.items():
  sd=bb.signed(baseSamples[sampleIds],margin=2.);allow=srcD[k][sampleIds]+np.maximum(.095,baseD[k][sampleIds]);sel=np.flatnonzero(sd+allow<max(.5,3*trust));idx=sampleIds[sel]
  if len(idx):
   grad=bb.grad(baseSamples[idx]);M.append(-mat(sid[idx],grad[:,None,:]*sb[idx,:,None]));rhs.append(sd[sel]+allow[sel])
 xx=Q-center;tr=xx[F];gv=np.zeros_like(Q)
 for k in range(3):np.add.at(gv,F[:,k],np.cross(tr[:,(k+1)%3],tr[:,(k+2)%3])/(6*V))
 g0=csr_matrix(gv[vi].ravel()[None]);M.extend([g0,-g0]);rhs.extend([np.array([max(1.0499,baseVol)-baseVol]),np.array([baseVol-min(.9501,baseVol)])])
 # All currently separated conservative neighboring face pairs (no slack).
 guardInd=[];guardAx=[];guardRhs=[];targetInd=[];targetAx=[];targetRhs=[];grp=[];group=0
 for k,(Y,G,U,_)in opp.items():
  for i,j in initial[k]:
   ax=proposed(i,j,Y,G,U);lo=float(np.min(U[G[j]]@ax))
   for v in F[i]:targetInd.append([v]);targetAx.append([ax]);targetRhs.append(lo-float(Q[v]@ax)-.0005);grp.append(group)
   group+=1
  close=broad(Q,F,U,G,fi,np.sqrt(3)*trust+EPS)
  for i0 in range(0,len(close),2048):
   ij=close[i0:i0+2048];A0=Q[F[ij[:,0]]];B0x=U[G[ij[:,1]]];axes,valid=axes_at(A0,B0x);l,h=oriented_gaps(A0,B0x,axes);v=np.c_[np.where(valid,l,-np.inf),np.where(valid,h,-np.inf)];best=v.argmax(1);gap=v[np.arange(len(v)),best];ok=gap>EPS
   for (i,j),ax,gg in zip(ij[ok],axes[np.arange(len(axes)),best%axes.shape[1]][ok]*np.where(best[ok,None]<axes.shape[1],1.,-1.),gap[ok]):
    lo=float(np.min(U[G[j]]@ax));margin=min(.0005,gg*.2)
    for x in F[i]:guardInd.append([x]);guardAx.append([ax]);guardRhs.append(lo-float(Q[x]@ax)-margin)
 print('ANT_GUARDS',len(guardInd),'target',group,flush=True)
 if guardInd:M.append(mat(np.asarray(guardInd),np.asarray(guardAx)));rhs.append(np.asarray(guardRhs))
 # Nonadjacent self: protect all positive separators in expanded swept
 # AABB neighborhood, allowing both free triangle endpoints to vary.
 close=broad(Q,F,Q,F,fi,2*np.sqrt(3)*trust+EPS);close=np.unique(np.sort(close,1),axis=0);close=close[close[:,0]!=close[:,1]];close=close[~(F[close[:,0],:,None]==F[close[:,1],None,:]).any((1,2))]
 si=[];sv=[];sr=[]
 for i0 in range(0,len(close),2048):
  ij=close[i0:i0+2048];A0=Q[F[ij[:,0]]];B0x=Q[F[ij[:,1]]];axes,valid=axes_at(A0,B0x);l,h=oriented_gaps(A0,B0x,axes);v=np.c_[np.where(valid,l,-np.inf),np.where(valid,h,-np.inf)];best=v.argmax(1);gap=v[np.arange(len(v)),best];ok=gap>EPS
  for (i,j),ax,gg in zip(ij[ok],axes[np.arange(len(axes)),best%axes.shape[1]][ok]*np.where(best[ok,None]<axes.shape[1],1.,-1.),gap[ok]):
   margin=min(.0005,gg*.2)
   for a in F[i]:
    for b in F[j]:
     si.append([a,b]);sv.append([ax,-ax]);sr.append(float((Q[b]-Q[a])@ax)-margin)
 print('ANT_SELF_GUARDS',len(close),len(si),flush=True)
 if si:M.append(mat(np.asarray(si),np.asarray(sv)));rhs.append(np.asarray(sr))
 M=vstack(M,format='csr');rhs=np.concatenate(rhs);CM=mat(np.asarray(targetInd),np.asarray(targetAx));SM=coo_matrix((-np.ones(len(grp)),(np.arange(len(grp)),grp)),shape=(len(grp),group)).tocsr()
 # Preserve coherent free displacements via edge differences.
 ES=E[active[E].any(1)];LS=L[active[E].any(1)];vec=1/np.sqrt(np.maximum(LS,.2));I=[];J=[];VV=[]
 for k in range(2):
  for a in range(3):
   ix=m[ES[:,k]];ok=ix>=0;I.extend(3*np.flatnonzero(ok)+a);J.extend(3*ix[ok]+a);VV.extend((1 if k else -1)*vec[ok])
 B=coo_matrix((VV,(I,J)),shape=(3*len(ES),nn)).tocsr();ne=B.shape[0];I0=eye(nn,format='csr');I1=eye(ne,format='csr');zero=lambda a,b:csr_matrix((a,b))
 mat0=vstack([hstack([M,zero(M.shape[0],nn),zero(M.shape[0],ne),zero(M.shape[0],group)]),hstack([CM,zero(CM.shape[0],nn),zero(CM.shape[0],ne),SM]),hstack([I0,-I0,zero(nn,ne),zero(nn,group)]),hstack([-I0,-I0,zero(nn,ne),zero(nn,group)]),hstack([B,zero(ne,nn),-I1,zero(ne,group)]),hstack([-B,zero(ne,nn),-I1,zero(ne,group)])],format='csr')
 cost=np.r_[np.zeros(nn),np.full(nn,.08),np.full(ne,.05),np.full(group,300.)]

 # Sequential exact-shape relinearization. A failed trial supplies additional
 # cuts at its actual rounded shape; no threshold relaxation. Keep all prior
 # hard separated-pair and source bone constraints.
 rhs0=np.r_[rhs,targetRhs,np.zeros(2*nn+2*ne)];AA0=mat0;bb0=rhs0
 row={'radius':radius,'trust':trust,'activeVertices':len(vi),'activeFaces':len(fi),'guardRows':len(guardInd),'selfGuardRows':len(si),'selfBroad':len(close),'solver':None,'shapeRounds':[],'trials':[]};delta=None
 def cut_at(y):
  d0=(y-Q)[vi].ravel();tri=y[FF];a=tri[:,1]-tri[:,0];b=tri[:,2]-tri[:,0];cr=np.cross(a,b);cn=N(cr);nr=cr/np.maximum(cn[:,None],1e-20);ar=cn/AA;g1=np.cross(b,nr)/AA[:,None];g2=np.cross(nr,a)/AA[:,None];ma=mat(FF,np.stack([-g1-g2,g1,g2],1))
  d=y[EF[:,1]]-y[EF[:,0]];ln=N(d);er=ln/LL;dr=d/np.maximum(ln[:,None],1e-20)/LL[:,None];me=mat(EF,np.stack([-dr,dr],1))
  out=[];rv=[];counts=[]
  for m0,ratio,old in [(ma,ar,ab[fi]),(me,er,eb[ei])]:
   lo=np.minimum(.5,old);hi=np.maximum(2.,old)
   # Small extra inward margin only for actually violated bounds; exact guard remains final.
   low=ratio<lo;high=ratio>hi
   if low.any():z=m0[low];out.append(-z);rv.append(ratio[low]-lo[low]-.00005-z@d0)
   if high.any():z=m0[high];out.append(z);rv.append(hi[high]-ratio[high]-.00005+z@d0)
   counts.extend([int(low.sum()),int(high.sum())])
  if not out:return None,None,counts
  z=vstack(out,format='csr');return hstack([z,zero(z.shape[0],nn),zero(z.shape[0],ne),zero(z.shape[0],group)],format='csr'),np.concatenate(rv),counts

 # Freeze only the free vertices of unresolved exact-shape residual faces,
 # then rebuild the original hard-constrained LP and relinearize. This is a
 # temporary numerical cohort, NOT a change of anatomical owners.
 frozen={409,410,414,1280,1286,1289};assert all(active[v] and free[v] for v in frozen);row['frozenCohorts']=[]
 for cohort in range(2):
  AA0=mat0;bb0=rhs0;last=None
  bounds=[(0.,0.) if int(v) in frozen else (-trust,trust) for v in vi for _ in range(3)]+[(0,None)]*(nn+ne+group)
  for roundId in range(10):
   sol=linprog(cost,A_ub=AA0,b_ub=bb0,bounds=bounds,method='highs',options={'time_limit':18})
   row['solver']=sol.message
   if sol.x is None:row['shapeRounds'].append({'cohort':cohort,'round':roundId,'solver':sol.message});break
   d=np.zeros_like(Q);d[vi]=sol.x[:nn].reshape(-1,3);raw=((Q+d)*s).astype('<f4');raw[pin]=B0[pin];y=raw.astype(float)/s;sh=shape(y);last=y
   rr={'cohort':cohort,'round':roundId,'frozen':len(frozen),'shape':sh,'maxMoveMm':float(N(y-Q).max()),'objective':float(sol.fun),'slack':float(sol.x[-group:].sum())};row['shapeRounds'].append(rr)
   print('ANT_COHORT_SHAPE',cohort,roundId,len(frozen),sh,flush=True)
   if not any(sh[k]for k in ['areaNew','areaWorse','edgeNew','edgeWorse','negativeNormals'])and sh['pinExact']and min(.95,baseVol)<=sh['volumeRatio']<=max(1.05,baseVol):
    ps=sample(y);cutRows=[];cutRhs=[];boneInfo={};d0=(y-Q)[vi].ravel();badBone=[]
    for k,bb in bones.items():
     signed=bb.signed(ps);dd=np.maximum(-signed,0)-srcD[k];idx=np.flatnonzero(dd>np.maximum(.1,baseD[k])+1e-6);badBone.extend(idx.tolist())
     boneInfo[k]={'newOrWorse':len(idx),'maxExcess':float((dd[idx]-np.maximum(.1,baseD[k][idx])).max())if len(idx)else 0.,'ids':idx.tolist()}
     if len(idx):
      assert np.all(active[sid[idx]].any(1)),('unchanged sample mismatch',k)
      grad=bb.grad(ps[idx]);z=mat(sid[idx],grad[:,None,:]*sb[idx,:,None]);allow=srcD[k][idx]+np.maximum(.1,baseD[k][idx])
      cutRows.append(-z);cutRhs.append(signed[idx]+allow-.0001-z@d0)
    rr['boneExact']=boneInfo;rr['boneResidualIds']=sorted(set(badBone));print('ANT_BONE_CUT',cohort,roundId,boneInfo,flush=True)
    if not badBone:delta=y-Q;break
    z=vstack(cutRows,format='csr');z=hstack([z,zero(z.shape[0],nn),zero(z.shape[0],ne),zero(z.shape[0],group)],format='csr');AA0=vstack([AA0,z],format='csr');bb0=np.r_[bb0,np.concatenate(cutRhs)]
    continue
   z,v,counts=cut_at(y);rr['cutCounts']=counts
   if z is None:break
   AA0=vstack([AA0,z],format='csr');bb0=np.r_[bb0,v]
  if delta is not None:break
  if last is None:break
  ac=N(area(last))/Ar;ec=N(last[E[:,1]]-last[E[:,0]])/L
  badA=np.flatnonzero((deficit(ac)>deficit(ab)+1e-5)|((deficit(ab)==0)&(deficit(ac)>0)))
  badE=np.flatnonzero((deficit(ec)>deficit(eb)+1e-5)|((deficit(eb)==0)&(deficit(ec)>0)))
  boneResidual=row['shapeRounds'][-1].get('boneResidualIds',[]);ids=np.unique(np.r_[F[badA].ravel(),E[badE].ravel(),sid[boneResidual].ravel()]);ids={int(x)for x in ids if active[int(x)]}
  new=ids-frozen;row['frozenCohorts'].append({'cohort':cohort,'faces':badA.tolist(),'edges':badE.tolist(),'boneResidualIds':boneResidual,'newFreeVertices':sorted(new)})
  if not new:break
  frozen.update(new)
 if delta is None:return row,None
 basePair={k:hits(Q,F,U,G,fi)for k,(Y,G,U,_)in regs.items()if k!=target};sourcePair={k:hits(X,F,Y,G,fi)[0]for k,(Y,G,U,_)in opp.items()}
 # Source targets include every conflict; fixed/nonmoving targets may lie outside.
 assert all(len(basePair[k][0]-sourcePair[k])==len(initial[k])for k in opp)
 # Nonadjacent and shared-feature self.
 selfBase=hits(Q,F,Q,F,fi,True);pp=np.array(sorted({tuple(sorted((i,j)))for i in fi for v in F[i]for j in inc[int(v)]if i!=j}),int);fa=F[pp[:,0]];fb=F[pp[:,1]];mm=fa[:,:,None]==fb[:,None,:];ma=mm.any(2);mb=mm.any(1);cc=ma.sum(1);shared={}
 for k in [1,2]:
  ok=cc==k;a=fa[ok];b=fb[ok];ms=ma[ok];mt=mb[ok];shared[k]=(pp[ok],a[ms].reshape(-1,k),a[~ms].reshape(-1,3-k),b[~mt].reshape(-1,3-k))
 def sharedbad(y):
  out=set()
  for k,(ids,S,U,V)in shared.items():
   for j in range(0,len(ids),4096):
    z,_=certify_shared(y,y,S[j:j+4096],U[j:j+4096],V[j:j+4096],max_depth=0);out.update((k,*map(int,p))for p in ids[j:j+4096][list(z.keys())])
  return out
 bs0=sharedbad(Q);best=None
 for alpha in [1.]:
  raw=((Q+alpha*delta)*s).astype('<f4');raw[pin]=B0[pin];y=raw.astype(float)/s;sh=shape(y);t={'alpha':alpha,'shape':sh,'maxMoveMm':float(N(y-Q).max())};row['trials'].append(t)
  if any(sh[k]for k in ['areaNew','areaWorse','edgeNew','edgeWorse','negativeNormals'])or not sh['pinExact']or not min(.95,baseVol)<=sh['volumeRatio']<=max(1.05,baseVol):print('ANT_REJECT shape',radius,trust,alpha,sh,flush=True);continue
  ps=sample(y);bo={}
  for k,bb in bones.items():
   dd=np.maximum(-bb.signed(ps),0)-srcD[k];bo[k]={'newOrWorse':int((dd>np.maximum(.1,baseD[k])+1e-6).sum()),'max':float(dd.max())}
  t['bone']=bo
  if any(v['newOrWorse']for v in bo.values()):continue
  x=hits(y,F,y,F,fi,True);sbx=sharedbad(y);t['self']={'new':len(x[0]-selfBase[0]),'unknownNew':len(x[1]-selfBase[1]),'sharedNew':len(sbx-bs0)}
  if any(t['self'].values()):continue
  checks=[]
  for k,(P0,G,U,_)in regs.items():
   if k==target:continue
   n,nu=hits(y,F,U,G,fi);b,bu=basePair[k];o={'id':k,'before':len(b),'after':len(n),'added':len(n-b),'removed':len(b-n),'unknownNew':len(nu-bu)}
   if k in opp:o.update({'sourceRelativeBefore':len(b-sourcePair[k]),'sourceRelativeAfter':len(n-sourcePair[k])})
   checks.append(o)
  t['other']=checks
  before=sum(len(v)for v in initial.values());after=sum(x['sourceRelativeAfter']for x in checks if 'sourceRelativeAfter'in x);t['targetBefore']=before;t['targetAfter']=after
  if after>=before or any(x['added']or x['unknownNew']for x in checks):continue
  if best is None or after<best[0]:best=(after,raw.copy(),t.copy())
  print('ANT_RELATIVE_ACCEPT',radius,trust,alpha,before,after,flush=True)
 return row,best
out={'scope':__doc__,'originalSHA':H(B0.tobytes()),'initialCounts':{k:len(v)for k,v in initial.items()},'baseVolumeRatio':baseVol,'rows':[],'releaseReady':False};best=None
for radius,trust in [(2.5,.02)]:
 row,x=evaluate(radius,trust);out['rows'].append(row)
 if x is not None and (best is None or x[0]<best[0]):best=x
 (W/'receipt.json').write_text(json.dumps(out,indent=2))
if best is not None:
 n,raw,t=best;p=W/'candidate.f32';p.write_bytes(raw.tobytes());out['best']={'targetAfter':n,'candidateSHA':H(p.read_bytes()),'trial':t}
out['relativeCandidate']=best is not None;out['complete']=True;(W/'receipt.json').write_text(json.dumps(out,indent=2));print('ANT_JOINT_OUTCOME '+json.dumps(out,separators=(',',':')),flush=True)
