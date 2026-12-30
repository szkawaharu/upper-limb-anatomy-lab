"""Visible middle-deltoid high-angle shape correction with divergence-free
compact translation and traceless affine vector-potential fields. Keep
all original exact owner buffers untouched and every already passing
edge/area and sampled source bone/closed-upper-trap depth guard active.
Internal trials are not accepted publication candidates."""
from pathlib import Path
import numpy as np,json,hashlib,re,sys,gzip,time
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.sparse import csr_matrix,coo_matrix,eye,hstack,vstack
from scipy.optimize import linprog
import vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
D=Path('work0330');R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0600/results');prev=Path('work0430/results');A=D/'payload';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1);radius=float(sys.argv[1]);spacing=float(sys.argv[2]);mode=sys.argv[3];tag=f'delt-visible-{mode}-{radius:g}-{spacing:g}';a=135;keys=['v60DeltMid'];xs=[];qs=[];cs=[];fs=[];regions=[];beg=0
for k in keys:
 x=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;q=np.fromfile(R.parent/f'{k}-135.f32','<f4').reshape(-1,3).astype(float)/S;f=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4');c=((w==0)|(w==1));xs.append(x);qs.append(q);cs.append(c);fs.append(f+beg);regions.append(slice(beg,beg+len(x)));beg+=len(x)
X=np.concatenate(xs);Q=np.concatenate(qs);C=np.concatenate(cs);F=np.concatenate(fs);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);area=lambda T:np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]);ar0=N(area(X[F]));metrics=lambda V:(N(V[E[:,1]]-V[E[:,0]])/le,N(area(V[F]))/ar0)
e,a0=metrics(Q);badE=(e<.5)|(e>2);badA=(a0<.5)|(a0>2)
ref=json.load(open(O/'deltoid-stock-and-raw0600.json'));visible=np.array(ref['visibleBadSourceIDs'],int);target=visible[badA[visible]];seed=np.unique(F[target]);seed=seed[~C[seed]];print('VISIBLE_TARGET',len(target),'vertices',len(seed),flush=True)
cells=np.floor(Q[seed]/spacing).astype(int);_,inv=np.unique(cells,axis=0,return_inverse=True);centers=[]
for i in range(inv.max()+1):
 p=Q[seed[inv==i]];centers.append(p[np.argmin(N(p-p.mean(0)))])
center=np.array(centers);rad=np.minimum(radius,.92*cKDTree(Q[C]).query(center)[0]);valid=rad>.08;center=center[valid];rad=rad[valid];K=len(center);Bdim=11 if mode=='affine'else 3;n=Bdim*K
# Add all nearby free vertices, active set includes conservative 3mm reach.
active=np.flatnonzero((~C)&(cKDTree(center).query(Q)[0]<radius+3.5));ix=np.full(len(Q),-1,int);ix[active]=np.arange(len(active));ee=E[(ix[E]>=0).any(1)];ff=F[(ix[F]>=0).any(1)];ei=np.flatnonzero((ix[E]>=0).any(1));fi=np.flatnonzero((ix[F]>=0).any(1));le0=le[ei];ar00=ar0[fi]
print('PATCH',tag,'centers',K,'vars',n,'active',len(active),'faces',len(ff),'bad seeds',len(seed),'pin support min',float(rad.min()),flush=True)
# 8 trace-free affine matrices, normalized by support radius.
M=[]
for i in range(3):
 for j in range(3):
  if i!=j:
   z=np.zeros((3,3));z[i,j]=1;M.append(z)
M.extend([np.diag([1.,-1.,0.])/np.sqrt(2),np.diag([1.,1.,-2.])/np.sqrt(6)]);M=np.array(M)
def weights(V,c,r):
 q=V-c;L=N(q);inner=.2*r;u=np.clip((L-inner)/(r-inner),0,1);w=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(r-inner);g=np.divide(q,L[:,None],out=np.zeros_like(q),where=L[:,None]>0)*dw[:,None]
 W=(w+.5*np.sum(g*q,1))[:,None,None]*np.eye(3)[None]-.5*q[:,:,None]*g[:,None,:]
 if Bdim==3:return W
 # v=A*r/radius has zero divergence, curl(-r cross v / 3)=v.
 v=np.einsum('kij,nj->nki',M,q)/r;pot=-np.cross(q[:,None,:],v)/3.;aff=w[:,None,None]*v+np.cross(g[:,None,:],pot)
 return np.concatenate([W,aff.transpose(0,2,1)],axis=2)
def basis(V):
 p=V[active];tree=cKDTree(p);rr=[];cc=[];vv=[]
 for i,(c,r) in enumerate(zip(center,rad)):
  ii=np.array(tree.query_ball_point(c,r),int)
  if not len(ii):continue
  W=weights(p[ii],c,r);rr.append(np.broadcast_to(3*ii[:,None,None]+np.arange(3)[None,:,None],W.shape).ravel());cc.append(np.broadcast_to(Bdim*i+np.arange(Bdim)[None,None,:],W.shape).ravel());vv.append(W.ravel())
 return csr_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(len(p)*3,n))
def jac(verts,g):
 rr=np.repeat(np.arange(len(verts)),verts.shape[1]*3);cc=(3*ix[verts][...,None]+np.arange(3)).ravel();v=g.ravel();m=(cc>=0)&(v!=0);return csr_matrix((v[m],(rr[m],cc[m])),shape=(len(verts),len(active)*3))
def geom(V,deriv=False):
 z=V[ee[:,1]]-V[ee[:,0]];l=N(z);er=l/le0;T=V[ff];e=T[:,1]-T[:,0];f=T[:,2]-T[:,0];v=np.cross(e,f);ar=N(v)/ar00
 if not deriv:return np.r_[er,ar]
 de=z/l[:,None]/le0[:,None];Je=jac(ee,np.stack((-de,de),1));nn=v/N(v)[:,None];b=np.cross(f,nn)/ar00[:,None];c=np.cross(nn,e)/ar00[:,None];Ja=jac(ff,np.stack((-b-c,b,c),1));return np.r_[er,ar],vstack([Je,Ja])
sid=np.concatenate([np.repeat(active[:,None],3,1),np.c_[ee,ee[:,0]],ff]);sb=np.concatenate([np.tile([1.,0.,0.],(len(active),1)),np.tile([.5,.5,0.],(len(ee),1)),np.full((len(ff),3),1/3)])
sample=lambda V:np.sum(V[sid]*sb[:,:,None],1)
x0=sample(X);q0=sample(Q);print('SAMPLES',len(sid),flush=True)
# Bone/closed upper signed depth guard relative to original source and
# verified already-rejected high base. No new adverse depth allowed.
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in atlas['verified']};boneIds={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};boneIds.update({x['id']:x['file']for x in man});assert len(boneIds)==82
r=json.load(gzip.open(D/'repo/research/20261231-0200/rig-stock0200-receipt.json.gz'));rig=next(x['bones']for x in r['stockFrames']if x['angle']==135 and x['yaw']==315);identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def surface(V,F):
 b=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V,deep=True));b.SetPoints(pt);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));b.SetPolys(cells);return b
def distance(b):
 ed=vtk.vtkFeatureEdges();ed.SetInputData(b);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();assert ed.GetOutput().GetNumberOfCells()==0;di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b);return di
bones=[]
def add_guard(name,basepoly,sourcepoly,rot,off,rest):
 v=vtk_to_numpy(basepoly.GetPoints().GetData()).astype(float);lo=v.min(0);hi=v.max(0);bq=rot.inv().apply(q0-off)+rest;sel=np.flatnonzero(((bq>=lo-5)&(bq<=hi+5)).all(1))
 if not len(sel):return
 di=distance(basepoly);d0=distance(sourcepoly)if sourcepoly is not basepoly else di;srcD=np.array([d0.EvaluateFunction(z)for z in x0[sel]]);baseD=np.array([di.EvaluateFunction(z)for z in bq[sel]]);absolute=np.maximum(-srcD,0)+.1;allow=np.maximum(absolute,-baseD);bones.append((name,basepoly,di,rot,off,rest,sel,allow,absolute,baseD));print('GUARD',name,len(sel),'baseAbsoluteBad',int((baseD+absolute<0).sum()),flush=True)
for k,fn in boneIds.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ids[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();b=r.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();q=rig.get(k,identity);rot=Rotation.from_quat(q['q']);off=np.array(q['p'])/S;rest=np.array(q['rest'])/S;add_guard(k,b,b,rot,off,rest)
f=np.fromfile(A/'trap-faces.u32','<u4').reshape(-1,3);x=np.fromfile(A/'trap-rest-mm.f64','<f8').reshape(-1,3);y=np.fromfile(D/'results/ribcurl-cut-12-4-135.f32','<f4').reshape(-1,3).astype(float)/S;add_guard('upperTrapClosed',surface(y,f),surface(x,f),Rotation.identity(),np.zeros(3),np.zeros(3))
def bonevalues(V,deriv=False):
 pts=sample(V);rows=[];m=[];absM=[];ns=[]
 for k,b,di,rot,off,rest,sel,allow,ab,baseD in bones:
  z=rot.inv().apply(pts[sel]-off)+rest;d=np.array([di.EvaluateFunction(i)for i in z]);m.append(d+allow);absM.append(d+ab);ns.append((k,len(sel)))
  if deriv:
   gg=[]
   for x in z:
    g=[0.,0.,0.];di.EvaluateGradient(x,g);gg.append(g)
   g=rot.apply(np.array(gg));rows.append(jac(sid[sel],sb[sel,:,None]*g[:,None,:]))
 return np.concatenate(m),np.concatenate(absM),vstack(rows)if deriv else None,ns
def flow(V,coef,steps=12):
 p=V[active].copy();cc=coef.reshape(-1,Bdim);use=np.flatnonzero(N(cc)>1e-12)
 def vel(p):
  tree=cKDTree(p);oo=np.zeros_like(p)
  for i in use:
   ids=np.array(tree.query_ball_point(center[i],rad[i]),int)
   if len(ids):oo[ids]+=np.einsum('nij,j->ni',weights(p[ids],center[i],rad[i]),cc[i])
  return oo
 h=1/steps
 for _ in range(steps):
  a=vel(p);b=vel(p+h*.5*a);c=vel(p+h*.5*b);d=vel(p+h*c);p+=h*(a+2*b+2*c+d)/6
 Y=V.copy();Y[active]=p;Y=(Y*S).astype('<f4').astype(float)/S;assert np.array_equal(Y[C],Q[C]);return Y
def metr(V):
 e,a=metrics(V);badE=(e<.5)|(e>2);badA=(a<.5)|(a>2);loss=float(np.maximum(.5-e,0).sum()+np.maximum(e-2,0).sum()+np.maximum(.5-a,0).sum()+np.maximum(a-2,0).sum())
 return {'edgeBad':int(badE.sum()),'areaBad':int(badA.sum()),'edgeRange':[float(e.min()),float(e.max())],'areaRange':[float(a.min()),float(a.max())],'loss':loss,'maxMoveMm':float(N(V-Q).max())}
def bone_report(bm,am,ns):
 i=0;out={}
 for name,l in ns:
  p=bm[i:i+l];q=am[i:i+l];i+=l;out[name]={'guardViolations':int((p<-1e-6).sum()),'absBad':int((q<0).sum()),'guardMinMm':float(p.min(initial=0)),'absoluteMaxExtraMm':float(.1-q.min(initial=.1))}
 return out
def vismetrics(V):
 e,a=metrics(V);z=a[target];bad=(z<.5)|(z>2);return {'visibleBad':int(bad.sum()),'visibleDeficit':float(np.maximum(.5-z,0).sum()+np.maximum(z-2,0).sum())}
V=Q.copy();old=metr(V);bm,am,_,ns=bonevalues(V);init_bm=bm.copy();initial={**old,**vismetrics(V),'bones':bone_report(bm,am,ns)};print('INITIAL',initial,flush=True)
g0=geom(Q);loG=np.minimum(.5,g0);hiG=np.maximum(2.,g0);targetRows=np.r_[np.zeros(len(ee),bool),np.isin(fi,target)]
history=[];I=eye(n,format='csr');empty=lambda r,c:csr_matrix((r,c));cuts=set();shapeCuts=set();stale=0;oldLoss=initial['visibleDeficit']
for it in range(10):
 Bv=basis(V);g,Jg=geom(V,True);Jg=Jg@Bv;bm,am,Jb,ns=bonevalues(V,True);Jb=Jb@Bv
 vg=np.r_[g-loG,hiG-g];G=vstack([Jg,-Jg]);trust=.16 if it<5 else .22
 rn=np.asarray(abs(G).sum(1)).ravel();hard=(rn>0)&(vg<rn*trust+.01);vg=np.maximum(vg,0);reserve0=np.minimum(vg,.0005);vg-=reserve0
 if shapeCuts:
  si=np.array(sorted(shapeCuts),int);hard[si]=rn[si]>0
 br=np.asarray(abs(Jb).sum(1)).ravel();bh=(br>0)&(bm<br*trust+.025);reserve=np.minimum(np.maximum(bm,0),.003)
 if cuts:
  ci=np.array(sorted(cuts),int);bh[ci]=br[ci]>0;reserve[ci]=np.maximum(reserve[ci],.001)
 soft=np.flatnonzero(((g<.5)|(g>2))&(np.asarray(abs(Jg).sum(1)).ravel()>0));nb=len(soft)
 if not nb:break
 sg=np.where(g[soft]<.5,1.,-1.);tg=np.where(sg>0,.5,2.);rhsSoft=sg*(g[soft]-tg)
 JS=Jg[soft].multiply(sg[:,None]).tocsr()
 M0=vstack([hstack([-G[hard],empty(int(hard.sum()),n+nb)]),hstack([-Jb[bh],empty(int(bh.sum()),n+nb)]),hstack([-JS,empty(nb,n),-eye(nb,format='csr')]),hstack([I,-I,empty(n,nb)]),hstack([-I,-I,empty(n,nb)])],format='csr');rhs=np.r_[vg[hard],bm[bh]-reserve[bh],rhsSoft,np.zeros(2*n)]
 obj=np.r_[np.zeros(n),np.full(n,.10),np.where(targetRows[soft],1.,.08)]
 print('LP',it,'shapeHard',int(hard.sum()),'target',nb,'visible',int(targetRows[soft].sum()),'boneHard',int(bh.sum()),'nnz',M0.nnz,flush=True)
 result=linprog(obj,A_ub=M0,b_ub=rhs,bounds=[(-trust,trust)]*n+[(0,None)]*(n+nb),method='highs-ipm',options={'time_limit':55})
 if not result.success:print('FAIL_LP',result.message,flush=True);break
 chosen=None
 for step in (1.,.5,.25,.125,.0625,.03125):
  Y=flow(V,result.x[:n]*step);gg=geom(Y);ns0=np.flatnonzero((gg<loG-1e-5)|(gg>hiG+1e-5));ne=np.flatnonzero(((gg<.5)|(gg>2))&((g0>=.5)&(g0<=2)));mb,ma,_,nn=bonevalues(Y);viol=np.flatnonzero(mb<-1e-5);newAbs=np.flatnonzero((am>=0)&(ma<0));rr={**metr(Y),**vismetrics(Y)};loss=rr['visibleDeficit']
  if not len(ns0)and not len(ne)and not len(viol)and not len(newAbs)and loss<oldLoss-1e-5 and rr['maxMoveMm']<=5:chosen=(Y,rr,step,result.x[:n]*step,mb,ma,loss);break
  if step>=.25:
   shapeCuts.update(map(int,ns0[gg[ns0]<loG[ns0]]));shapeCuts.update(map(int,len(g)+ns0[gg[ns0]>hiG[ns0]]));cuts.update(map(int,viol));cuts.update(map(int,newAbs))
  print('REJECT',it,step,'shape',len(ns0),'newshape',len(ne),'boneGuard',len(viol),'newAbs',len(newAbs),'visibleDeficit',round(loss,4),flush=True)
 if chosen is None:
  stale+=1;print('CUT_RETRY',it,len(cuts),len(shapeCuts),flush=True)
  if stale>=3:break
  continue
 stale=0;V,old,step,coef,mb,ma,oldLoss=chosen;rr={**old,'bones':bone_report(mb,ma,nn),'step':step,'coefficients':coef.tolist(),'iteration':it};history.append(rr);print('ACCEPT',it,rr['edgeBad'],rr['areaBad'],rr['visibleBad'],round(oldLoss,4),round(rr['maxMoveMm'],3),flush=True)
 P=(V*S).astype('<f4');P[C]=(Q*S).astype('<f4')[C];P.tofile(O/f'v60DeltMid-{tag}-135.f32')
 q={'scope':'Local divergence-free posed-space correction for real visible middle-deltoid source faces; exact source owner bytes, discrete shape, all nearby bone samples guarded. Not tissue volume or continuous motion proof.','tag':tag,'centerMm':center.tolist(),'radiiMm':rad.tolist(),'mode':mode,'basisDimension':Bdim,'activeIDs':active.tolist(),'initial':initial,'history':history,'final':rr,'targetFaceIDs':target.tolist(),'candidateSHA':H(P.tobytes()),'releaseReady':False};(O/f'{tag}-135.json').write_text(json.dumps(q,indent=2))
 if oldLoss<=.001 or old['maxMoveMm']>4.9:break
if not history:
 (O/f'{tag}-135.json').write_text(json.dumps({'scope':'No accepted step','tag':tag,'initial':initial,'history':history,'final':initial,'releaseReady':False},indent=2))
print('DONE',tag,oldLoss,old,flush=True)
