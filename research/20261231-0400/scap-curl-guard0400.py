"""Research-only local compact curl correction for 30-degree shared-neighbor scapula contact.
Source owner vertices fixed; all affected source edge/area and sampled bone
constraints checked; exact independent self/mutual checks separate."""
from pathlib import Path
import numpy as np,json,re,hashlib,sys,time,gzip
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
from scipy.sparse import coo_matrix,csr_matrix,eye,hstack,vstack
from scipy.optimize import linprog
import vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
D=Path('work0330');A=D/'payload';O=Path('work0400/results');Rsrc=Path('/tmp/stock-trap0330/reference');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1)
keys=('v59TrapMiddle','v58RhomboidMinor','v58RhomboidMajor','v58Levator','v59TrapLower');base='shared-fit-0.5-local0.8-local2.5';xs=[];qs=[];cs=[];fs=[];regions=[];beg=0
for k in keys:
 x=np.fromfile(Rsrc/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;q=np.fromfile(O/f'{k}-{base}-30.f32','<f4').reshape(-1,3).astype(float)/S;f=np.fromfile(Rsrc/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(Rsrc/f'{k}-weights.bin','<f4');c=((w==0)|(w==1)).astype('u1');xs.append(x);qs.append(q);cs.append(c);fs.append(f+beg);regions.append(slice(beg,beg+len(x)));beg+=len(x)
X=np.concatenate(xs);Q=np.concatenate(qs);C=np.concatenate(cs);F=np.concatenate(fs)
radius=float(sys.argv[1]);spacing=float(sys.argv[2]);tag=f'scapcurl-guard-{radius:g}-{spacing:g}';t=time.time()
j=json.load(open(O/'scapula-targets0400.json'));ids=np.array(j['seedCombinedIDs'],int);assert (C[ids]==0).all()
# grid-stratified centers from affected original free vertices, with support limited by all exact fixed owners.
cells=np.floor(Q[ids]/spacing).astype(int);_,ii=np.unique(cells,axis=0,return_index=True);center=Q[ids[ii]].copy();rad=np.minimum(radius,.92*cKDTree(Q[C!=0]).query(center)[0]);k=len(rad);n=3*k
active=np.flatnonzero((C==0)&(cKDTree(center).query(Q)[0]<radius+4.));ix=np.full(len(Q),-1,int);ix[active]=np.arange(len(active));E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);ee=E[(ix[E]>=0).any(1)];ff=F[(ix[F]>=0).any(1)];le=N(X[ee[:,1]]-X[ee[:,0]]);area=lambda z:np.cross(z[:,1]-z[:,0],z[:,2]-z[:,0]);ar0=N(area(X[ff]))
sid=np.concatenate([np.repeat(active[:,None],3,1),np.c_[ee,ee[:,0]],ff]);sb=np.concatenate([np.tile([1.,0.,0.],(len(active),1)),np.tile([.5,.5,0.],(len(ee),1)),np.full((len(ff),3),1/3)])
sample=lambda V:np.sum(V[sid]*sb[:,:,None],1)
print('PROFILE',tag,'centers',k,'radius',rad.min(),rad.max(),'active',len(active),'faces',len(ff),'samples',len(sid),flush=True)
def weights(V,c,r):
 p=V-c;L=N(p);inner=.2*r;u=np.clip((L-inner)/(r-inner),0,1);w=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(r-inner);g=np.divide(p,L[:,None],out=np.zeros_like(p),where=L[:,None]>0)*dw[:,None]
 return (w+.5*np.sum(g*p,1))[:,None,None]*np.eye(3)[None]-.5*p[:,:,None]*g[:,None,:]
def basis(V):
 p=V[active];tree=cKDTree(p);rr=[];cc=[];vv=[]
 for i,(c,r) in enumerate(zip(center,rad)):
  ii=np.asarray(tree.query_ball_point(c,r),int)
  if not len(ii):continue
  W=weights(p[ii],c,r);rr.append(np.broadcast_to((3*ii[:,None,None]+np.arange(3)[None,:,None]),W.shape).ravel());cc.append(np.broadcast_to((3*i+np.arange(3)[None,None,:]),W.shape).ravel());vv.append(W.ravel())
 return csr_matrix((np.concatenate(vv),(np.concatenate(rr),np.concatenate(cc))),shape=(len(p)*3,n))
def jac(v,g):
 rr=np.repeat(np.arange(len(v)),v.shape[1]*3);cc=(3*ix[v][...,None]+np.arange(3)).ravel();val=g.ravel();keep=(cc>=0)&(val!=0)
 return csr_matrix((val[keep],(rr[keep],cc[keep])),shape=(len(v),len(active)*3))
def geom(V,deriv=False):
 z=V[ee[:,1]]-V[ee[:,0]];l=N(z);er=l/le;T=V[ff];e=T[:,1]-T[:,0];f=T[:,2]-T[:,0];v=np.cross(e,f);ar=N(v)/ar0
 if not deriv:return np.r_[er,ar]
 de=z/l[:,None]/le[:,None];Je=jac(ee,np.stack((-de,de),1));nn=v/N(v)[:,None];b=np.cross(f,nn)/ar0[:,None];c=np.cross(nn,e)/ar0[:,None];Ja=jac(ff,np.stack((-b-c,b,c),1))
 return np.r_[er,ar],vstack([Je,Ja])
# All 82 source bones; cull only by enclosing full patch movement bound.
html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));atlas=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);files={x['id']:x for x in atlas['verified']};B={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};B.update({x['id']:x['file']for x in man});assert len(B)==82
rig=json.load(open(A/'trap-compare-manifest.json'))['rig']['30'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
x0=sample(X);q0=sample(Q);bones=[]
for name,fn in B.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==files[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();b=r.GetOutput();v=vtk_to_numpy(b.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];lo=v.min(0);hi=v.max(0);q=rig.get(name,identity);rot=Rotation.from_quat(q['q']);off=np.array(q['p'])/S;rest=np.array(q['rest'])/S;y=rot.inv().apply(q0-off)+rest
 sel=np.flatnonzero(((y>=lo-5)&(y<=hi+5)).all(1))
 if not len(sel):continue
 b.GetPoints().SetData(numpy_to_vtk(v,deep=True));b.Modified();ed=vtk.vtkFeatureEdges();ed.SetInputData(b);ed.BoundaryEdgesOn();ed.NonManifoldEdgesOn();ed.FeatureEdgesOff();ed.ManifoldEdgesOff();ed.Update();assert ed.GetOutput().GetNumberOfCells()==0, name
 di=vtk.vtkImplicitPolyDataDistance();di.SetInput(b);d0=np.array([di.EvaluateFunction(z)for z in x0[sel]]);d1=np.array([di.EvaluateFunction(z)for z in y[sel]]);allow=np.maximum(-d0,0)+.1
 # On ribs, aim for 0.08mm to leave numerical margin. Others unchanged absolute 0.1.
 
 if name!='scapula':allow=np.maximum(allow,-d1);target=allow.copy()
 else:target=np.maximum(-d0,0)+.08
 bones.append((name,b,di,rot,off,rest,sel,allow,target))
 print('BONE',name,len(sel),int((d1+allow<0).sum()),flush=True)
def bonevalues(V,deriv=False):
 pts=sample(V);rows=[];m=[];target=[];names=[]
 for name,b,di,rot,off,rest,sel,allow,targ in bones:
  y=rot.inv().apply(pts[sel]-off)+rest;d=np.array([di.EvaluateFunction(z)for z in y]);m.append(d+allow);target.append(d+targ);names.append((name,len(sel)))
  if deriv:
   # EvaluateGradient gives outward signed distance gradient, transform back.
   gg=[]
   for z in y:
    g=[0.,0.,0.];di.EvaluateGradient(z,g);gg.append(g)
   g=rot.apply(np.array(gg));rows.append(jac(sid[sel],sb[sel,:,None]*g[:,None,:]))
 return np.concatenate(m),np.concatenate(target),vstack(rows) if deriv else None,names
def flow(V,coef,steps=12):
 p=V[active].copy();cc=coef.reshape(-1,3);use=np.flatnonzero(N(cc)>1e-12)
 def vel(p):
  # compact fields, tree recomputed for actual integration positions.
  tree=cKDTree(p);out=np.zeros_like(p)
  for i in use:
   ids=np.asarray(tree.query_ball_point(center[i],rad[i]),int)
   if len(ids):out[ids]+=np.einsum('nij,j->ni',weights(p[ids],center[i],rad[i]),cc[i])
  return out
 h=1/steps
 for _ in range(steps):
  k1=vel(p);k2=vel(p+h*.5*k1);k3=vel(p+h*.5*k2);k4=vel(p+h*k3);p+=h*(k1+2*k2+2*k3+k4)/6
 Y=V.copy();Y[active]=p;Y=(Y*S).astype('<f4').astype(float)/S;assert np.array_equal(Y[C!=0],Q[C!=0]);return Y
def report(V,bm,tm,ns):
 g=geom(V);res={'shapeBad':int(((g<.5)|(g>2)).sum()),'edgeRange':[float(g[:len(ee)].min()),float(g[:len(ee)].max())],'areaRange':[float(g[len(ee):].min()),float(g[len(ee):].max())],'bad':int((bm<0).sum()),'loss':float(np.maximum(-tm,0).sum()),'maxExtraMm':float(.1-bm.min(initial=.1)),'maxMoveMm':float(N(V-Q).max()),'byBone':{}}
 s=0
 for name,l in ns:
  p=bm[s:s+l];res['byBone'][name]=[int((p<0).sum()),float(np.maximum(-p,0).sum()),float(p.min(initial=0))];s+=l
 return res
V=Q.copy();history=[];cuts=set();shapeCuts=set();bm,tm,_,ns=bonevalues(V);old=report(V,bm,tm,ns);print('BASE_SHARED_RESEARCH',old,flush=True)
I=eye(n,format='csr');empty=lambda r,c:csr_matrix((r,c));initial=old;limit=.20
for it in range(6):
 Bv=basis(V);g,Jg=geom(V,True);Jg=Jg@Bv;bm,tm,Jb,ns=bonevalues(V,True);Jb=Jb@Bv
 # Hard bounds for all passing shapes and bone samples. Slack only currently failing bone target rows.
 vg=np.r_[g-.5002,1.9998-g];G=vstack([Jg,-Jg]);# don't force already very close to stricter numerical bounds to move
 vg=np.maximum(vg,0);
 if shapeCuts:
  ids=np.array(sorted(shapeCuts),int);vg[ids]-=np.minimum(.0005,np.maximum(vg[ids],0))
 trust=.12 if it<8 else .18
 rownorm=np.asarray(abs(G).sum(1)).ravel();sel=(rownorm>0)&(vg<rownorm*trust+.001);G=G[sel];vg=vg[sel]
 rownorm=np.asarray(abs(Jb).sum(1)).ravel();hard=(bm>=0)&(rownorm>0)&(bm<rownorm*trust+.04);
 if cuts:
  ci=np.array(sorted(cuts),int);hard[ci]=True
 reserve=np.zeros(len(bm));reserve[hard]=np.minimum(.02,np.maximum(bm[hard],0))
 if cuts:reserve[ci]=np.minimum(.006,np.maximum(bm[ci],0))
 soft=np.flatnonzero((tm<0)&(rownorm>0));nb=len(soft)
 if not nb:break
 Bmat=vstack([hstack([-G,empty(len(vg),n+nb)]),hstack([-Jb[hard],empty(int(hard.sum()),n+nb)]),hstack([-Jb[soft],empty(nb,n),-eye(nb,format='csr')]),hstack([I,-I,empty(n,nb)]),hstack([-I,-I,empty(n,nb)])],format='csr')
 rhs=np.r_[vg,bm[hard]-reserve[hard],tm[soft],np.zeros(2*n)];obj=np.r_[np.zeros(n),np.full(n,.15),np.ones(nb)]
 print('LP',it,'shape',len(vg),'hard',int(hard.sum()),'soft',nb,'nnz',Bmat.nnz,flush=True)
 sol=linprog(obj,A_ub=Bmat,b_ub=rhs,bounds=[(-trust,trust)]*n+[(0,None)]*(n+nb),method='highs',options={'time_limit':35})
 if not sol.success:print('FAIL',sol.message,flush=True);break
 chosen=None
 for step in (1.,.5,.25,.125):
  Y=flow(V,sol.x[:n]*step);mb,mt,_,nm=bonevalues(Y);r=report(Y,mb,mt,nm)
  newIds=np.flatnonzero((bm>=0)&(mb<-1e-6));new=len(newIds);v1=geom(Y);fails=np.flatnonzero((v1<.5)|(v1>2));newShape=np.r_[fails[v1[fails]<.5],len(v1)+fails[v1[fails]>2]];
  if step>=.5:cuts.update(map(int,newIds));shapeCuts.update(map(int,newShape))
  worseOther=sum(int((mb[sum(l for _,l in ns[:ii]):sum(l for _,l in ns[:ii+1])]<-1e-6).sum())for ii,(k,_) in enumerate(ns)if k!='scapula')
  if not r['shapeBad'] and worseOther==0 and r['loss']<old['loss']-1e-5 and new==0:chosen=(Y,r,step,sol.x[:n]*step);break
  print('REJECT_STEP',it,step,r['shapeBad'],new,worseOther,round(r['loss'],3),flush=True)
 if chosen is None:print('CUT_RETRY',it,len(cuts),len(shapeCuts),flush=True);continue
 V,old,st,coef=chosen;history.append({'it':it,'step':st,'coefficients':coef.tolist(),**old});print('ACCEPT',it,old,flush=True)
 P=(V*S).astype('<f4');P.tofile(O/f'{tag}-30.f32')
 for k,region in zip(keys,regions):P[region].tofile(O/f'{k}-{tag}-30.f32')
 (O/f'{tag}-30.json').write_text(json.dumps({'scope':__doc__,'tag':tag,'centerMm':center.tolist(),'radiiMm':rad.tolist(),'activeIDs':active.tolist(),'base':base,'initial':initial,'guardCuts':sorted(cuts),'shapeCuts':sorted(shapeCuts),'history':history,'final':old,'candidateSHA':H(P.tobytes()),'releaseReady':False},indent=2))
 if old['bad']==0:break
 if N(V-Q).max()>4.:break
print('DONE',tag,old,'seconds',time.time()-t,flush=True)
