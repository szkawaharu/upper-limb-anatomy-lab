"""Local trust-region LP for the *neighbor* of immutable historical trap:
explicit triangle separation slack, hard relative edge/area and sampled
bone-depth constraints. Candidate is independently re-audited from exact
Float32. No medical/continuum or publication acceptance."""
from pathlib import Path
import json,sys,time,hashlib,importlib.util,re
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix,eye,hstack,vstack
from scipy.sparse.csgraph import dijkstra
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
D=Path('work0300');R=Path('/tmp/stock-trap0300');A=D/'payload';S=.00555;K='v58RhomboidMinor';a=float(sys.argv[1]);method=sys.argv[2];rad=float(sys.argv[3]);tag=f'coupled-v7-{method}-{rad:g}';F=np.fromfile(R/'reference'/f'{K}-faces.bin','<u4').reshape(-1,3);X=np.fromfile(R/'reference'/f'{K}-rest.bin','<f4').reshape(-1,3).astype(float)/S;Q=np.fromfile(R/f'{K}-{a:g}.f32','<f4').reshape(-1,3).astype(float)/S;guard=np.fromfile(D/'results/rhomboid-protected.u8','u1').astype(bool)
sp=importlib.util.spec_from_file_location('axes',D/'contact-constraints0300.py');ax=importlib.util.module_from_spec(sp);sp.loader.exec_module(ax)
sp=importlib.util.spec_from_file_location('audit',D/'rhomb-audit0300.py');au=importlib.util.module_from_spec(sp);sp.loader.exec_module(au)
trF,trV,trX=au.neighbor(a,'v59TrapUpper');trV=trV.astype(float)/S;trC=np.fromfile(A/'trap-owner.u8','u1')
prior=json.load(open(D/f'rhomb-audit-base-{a:g}/receipt.json'));p=np.array([[i,j]for i,j,*_ in prior['rows']['v59TrapUpper']['newSourceSeparated']],int);isPinned=(trC[trF[p[:,1]]]!=0).all(1)
# Prioritize hard trapezius-pins but include other source-separated pairs.
seeds=np.unique(F[p[isPinned,0]]);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),1),axis=0);norm=lambda v:np.linalg.norm(v,axis=-1);le=norm(X[E[:,1]]-X[E[:,0]]);g=csr_matrix((np.r_[le,le],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X)));dist=dijkstra(g,indices=seeds,min_only=True);mv=np.flatnonzero((dist<=rad)&~guard);ix=np.full(len(X),-1,int);ix[mv]=np.arange(len(mv));nn=len(mv)*3
ef=E[(ix[E]>=0).any(1)];tf=F[(ix[F]>=0).any(1)];ei=np.flatnonzero((ix[E]>=0).any(1));ti=np.flatnonzero((ix[F]>=0).any(1));le0=norm(X[ef[:,1]]-X[ef[:,0]]);area=lambda z:np.cross(z[:,1]-z[:,0],z[:,2]-z[:,0]);ar0=norm(area(X[tf]));qe=norm(Q[ef[:,1]]-Q[ef[:,0]])/le0;qa=norm(area(Q[tf]))/ar0;qnormal=area(Q[tf]);qnormal=qnormal/norm(qnormal)[:,None];xnormal=area(X[tf]);xnormal=xnormal/norm(xnormal)[:,None];qCosX=np.sum(qnormal*xnormal,1);loCosX=np.minimum(.5,qCosX);loE=np.minimum(.5,qe);hiE=np.maximum(2.,qe);loA=np.minimum(.5,qa);hiA=np.maximum(2.,qa)
use=(ix[F[p[:,0]]]>=0).any(1);p=p[use&isPinned];isPinned=np.ones(len(p),bool)
print('PATCH',a,tag,'vertices',len(mv),'edges',len(ef),'faces',len(tf),'targets',len(p),'pinned targets',isPinned.sum(),flush=True)
# Bone depth constraints at all affected vertices, edge midpoints, face centers.
sid=np.concatenate((np.repeat(mv[:,None],3,axis=1),np.c_[ef,ef[:,1]],tf),axis=0);sb=np.concatenate((np.tile([1.,0.,0.],(len(mv),1)),np.tile([.5,.5,0.],(len(ef),1)),np.tile([1/3]*3,(len(tf),1))),axis=0)
sample=lambda z:np.sum(z[sid]*sb[:,:,None],axis=1)
srcPts=sample(X);basePts=sample(Q);bbmin=np.minimum(srcPts.min(0),basePts.min(0))-3;bbmax=np.maximum(srcPts.max(0),basePts.max(0))+3
manifest=json.loads((D/'atlas.log').read_text().split('V077_PINNED_ATLAS_PREFETCH ')[-1]);ids={x['id']:x for x in manifest['verified']};html=(D/'repo/index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));boneIds={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};boneIds.update({x['id']:x['file'] for x in man});rig=json.load(open(A/'trap-compare-manifest.json'))['rig'][str(int(a))]
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]};h=lambda b:hashlib.sha256(b).hexdigest()
def bone(k,fn):
 p=Path('/tmp/atlas0530')/fn;raw=p.read_bytes();assert h(raw)==ids[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();q=r.GetOutput();Y=vtk_to_numpy(q.GetPoints().GetData()).astype(float);Y=np.c_[-(Y[:,0]+14),1.70/S+(Y[:,2]-1341),Y[:,1]+72+.08/S];v=rig.get(k,identity);rot=Rotation.from_quat(v['q']);off=np.array(v['p'])/S;rest=np.array(v['rest'])/S;Z=rot.apply(Y-rest)+off
 if np.any(np.maximum(Y.max(0),Z.max(0))<bbmin)or np.any(np.minimum(Y.min(0),Z.min(0))>bbmax):return None
 q.GetPoints().SetData(numpy_to_vtk(Y,deep=True));q.Modified();di=vtk.vtkImplicitPolyDataDistance();di.SetInput(q);p0=srcPts;p1=rot.inv().apply(basePts-off)+rest
 near=np.flatnonzero(((np.minimum(p0,p1)<=Y.max(0)+2)&(np.maximum(p0,p1)>=Y.min(0)-2)).all(1));baseD=np.array([di.EvaluateFunction(v)for v in p1[near]]);srcD=np.array([di.EvaluateFunction(v)for v in p0[near]]);allow=np.maximum(-srcD,0)+np.maximum(.1,np.maximum(-baseD,0)-np.maximum(-srcD,0))
 return (k,di,rot,off,rest,near,allow,baseD,srcD)
bones=[v for k,fn in boneIds.items()if (v:=bone(k,fn)) is not None];print('BONES',[(x[0],len(x[5]))for x in bones],flush=True)
# Actual closed, consistently oriented historical trap as signed contact surface.
# All source/baseline sample distances explicitly read; exclude only samples
# whose baseline margin > maximum candidate displacement (sqrt(3)*.45).
def trap_surface(V,F):
 poly=vtk.vtkPolyData();pt=vtk.vtkPoints();pt.SetData(numpy_to_vtk(V.astype(float),deep=True));poly.SetPoints(pt);cells=vtk.vtkCellArray();co=np.c_[np.full(len(F),3),F].astype(np.int64).ravel();cells.SetCells(len(F),numpy_to_vtkIdTypeArray(co,deep=True));poly.SetPolys(cells);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly);return poly,di
t0,d0=trap_surface(trX,trF);t1,d1=trap_surface(trV,trF)
srcD=np.array([d0.EvaluateFunction(z)for z in srcPts]);baseD=np.array([d1.EvaluateFunction(z)for z in basePts]);allow=np.maximum(-srcD,0)+np.maximum(.1,np.maximum(-baseD,0)-np.maximum(-srcD,0))
near=np.flatnonzero(baseD+allow<=.81)
bones.append(('refinedTrapSignedSample',d1,Rotation.identity(),np.zeros(3),np.zeros(3),near,allow[near],baseD[near],srcD[near]))
print('TRAP_SIGNED',len(srcPts),len(near),flush=True)

# sparse Jacobian helper, residual >=0
def jac(vertices,grad):
 # grad shape [rows, corners, 3]
 rr=np.repeat(np.arange(len(vertices)),vertices.shape[1]*3);cc=(3*ix[vertices][...,None]+np.arange(3)).ravel();vv=grad.ravel();keep=(cc>=0)&(vv!=0);return csr_matrix((vv[keep],(rr[keep],cc[keep])),shape=(len(vertices),nn))
def geom(Y):
 d=Y[ef[:,1]]-Y[ef[:,0]];l=norm(d);er=l/le0;de=d/np.maximum(l[:,None],1e-20)/le0[:,None];Je=jac(ef,np.stack((-de,de),1))
 T=Y[tf];e=T[:,1]-T[:,0];f=T[:,2]-T[:,0];N=np.cross(e,f);ar=norm(N)/ar0;n=N/np.maximum(norm(N)[:,None],1e-20);b=np.cross(f,n)/ar0[:,None];c=np.cross(n,e)/ar0[:,None];Ja=jac(tf,np.stack((-b-c,b,c),1));orient=(np.sum(N*qnormal,1)-.5*norm(N))/ar0;wd=qnormal-.5*n;ob=np.cross(f,wd)/ar0[:,None];oc=np.cross(wd,e)/ar0[:,None];Jo=jac(tf,np.stack((-ob-oc,ob,oc),1));sourceOrient=(np.sum(N*xnormal,1)-loCosX*norm(N))/ar0;wd=xnormal-loCosX[:,None]*n;ob=np.cross(f,wd)/ar0[:,None];oc=np.cross(wd,e)/ar0[:,None];Jx=jac(tf,np.stack((-ob-oc,ob,oc),1))
 vals=np.r_[er-loE,hiE-er,ar-loA,hiA-ar,orient,sourceOrient];assert len(vals)==2*len(ef)+4*len(tf)
 return vals,vstack([Je,-Je,Ja,-Ja,Jo,Jx]),er,ar
def boneval(Y,jacobian=False):
 P=sample(Y);vals=[];rows=[];worst=[]
 for k,di,rot,off,rest,near,allow,baseD,srcD in bones:
  Z=rot.inv().apply(P[near]-off)+rest;v=np.array([di.EvaluateFunction(z)for z in Z]);margin=v+allow;vals.extend(margin.tolist());worst.append((k,float(margin.min(initial=100)),int((margin< -1e-6).sum())))
  if jacobian:
   grad=np.array([di.EvaluateGradient(z,[0.,0.,0.]) or [0.,0.,0.]for z in []]) # vtk modifies output list
   gg=[]
   for z in Z:
    g=[0.,0.,0.];di.EvaluateGradient(z,g);gg.append(g)
   gg=rot.apply(np.asarray(gg,float).reshape(-1,3));rows.append(jac(sid[near],sb[near,:,None]*gg[:,None,:]))
 return np.asarray(vals),vstack(rows)if rows else csr_matrix((0,nn)),worst
# exact target cut axis in given current state; slack per face pair and three corner rows.
T0=X[F[p[:,0]]];U0=trX[trF[p[:,1]]];T=Q[F[p[:,0]]];U=trV[trF[p[:,1]]]
axis,contact_rhs,gap,fixedOK,g0,ok=ax.choose(T0,U0,T,U,(ix[F[p[:,0]]]<0),'rest');assert ok.all()
sourceMargin=(T0@axis[:,:,None]).squeeze(2).min(1)-contact_rhs
margin=np.maximum(0.,np.minimum(.002,sourceMargin*.25))
print('STATIC_AXES',len(p),'fixed infeasible',int((~fixedOK).sum()),'source min gap',float(sourceMargin.min()),flush=True)
def contact(Y):
 T=Y[F[p[:,0]]];v=(T@axis[:,:,None]).squeeze(2)-contact_rhs[:,None]-margin[:,None];verts=F[p[:,0]].reshape(-1,1);J=jac(verts,np.repeat(axis,3,axis=0)[:,None,:]);return v.ravel(),J,np.maximum(-v.min(1),0)
# cuts to preserve exact baseline separation for newly colliding pairs.
hard={};sharedFrozen=set()
def add_cut(name,i,j,reference):
 key=(name,int(i),int(j));i,j=int(i),int(j)
 if key in hard:return
 if name=='self':G=F;W=reference;mov2=True
 else:G,W,_=au.neighbor(a,name);W=W.astype(float)/S;mov2=False
 fa=F[i];fb=G[j];T=reference[fa][None];U=W[fb][None];axes=ax.axes(T,U);g=ax.gaps(T,U,axes)[0];sel=np.argmax(g)
 if g[sel]<=1e-10:return # baseline may have touching or exact overlap, not a strict separating cut
 n=axes[0,sel];margin=min(.002,g[sel]*.5);hard[key]=(fa,fb,W,n,margin,mov2)
def hardval(Y):
 vals=[];rows=[]
 for fa,fb,W,n,margin,mov2 in hard.values():
  f1=np.repeat(fa,3);f2=np.tile(fb,3);U=(Y if mov2 else W)[f2];b=np.sum((Y[f1]-U)*n,1)-margin
  J=jac(f1[:,None],np.tile(n,(9,1,1)))
  if mov2:J=J-jac(f2[:,None],np.tile(n,(9,1,1)))
  vals.extend(b.tolist());rows.append(J)
 return np.array(vals),vstack(rows)if rows else csr_matrix((0,nn))
def truecheck(Y):
 P=(Y*S).astype('<f4');Y=P.astype(float)/S;assert np.array_equal(P[guard],(Q[guard]*S).astype('<f4'))
 v,_,er,ar=geom(Y);b,_,worst=boneval(Y);h0,_=hardval(Y)
 # actual candidate cannot newly cross or worsen existing ratios; identical off-patch.
 return Y,{'minShapeMargin':float(v.min(initial=0)), 'shapeViolations':int((v< -1e-6).sum()),'boneViolations':int((b< -1e-6).sum()),'minBoneMargin':float(b.min(initial=0)),'hardViolations':int((h0< -1e-6).sum()),'maxMoveMm':float(norm(Y-Q).max()),'boneWorst':worst}
I=eye(nn,format='csr');nT=len(p);Jsl=csr_matrix((np.ones(3*nT),(np.arange(3*nT),np.repeat(np.arange(nT),3))),shape=(3*nT,nT));zero=lambda n,m:csr_matrix((n,m))
history=[];best=None;Y=Q.copy();priorTarget=set(map(tuple,p[isPinned]));limit=.45;acceptedLoss=float(contact(Y)[2].sum());acceptedCount=len(p);acceptedTotal=len(prior['rows']['v59TrapUpper']['newSourceSeparated'])
# selected candidate after independent exact audits, never promote a failed trial.
stagnant=0
for it in range(15):
 vg,Jg,_,_=geom(Y);vb,Jb,_=boneval(Y,True);vh,Jh=hardval(Y);vc,Jc,deficit=contact(Y);trust=[.005,.01,.02,.03][min(it//4,3)]
 v=np.r_[vg,vb,vh];J=vstack([Jg,Jb,Jh]);
 reserve=np.zeros(len(v));reserve[len(vg)+len(vb)-len(near):len(vg)+len(vb)]=2e-4# only rows which can bind within trust box
 rownorm=np.asarray(abs(J).sum(1)).ravel();active=(rownorm>0)&(v<rownorm*trust+0.015)
 J=J[active];v=v[active];reserve=reserve[active]
 # keep baseline shape/bone current pass; epsilon reserve only where already near bound.
 rhs=v.copy()-reserve
 m=J.shape[0];off=(Y-Q)[mv].ravel()
 Bcur=np.array([[-min(trust,limit+v),min(trust,limit-v)]for v in off])
 for n in sharedFrozen:
  if ix[n]>=0:Bcur[3*ix[n]:3*ix[n]+3]=0
 M=vstack([hstack([-J,zero(m,nn+nT)]),hstack([-Jc,zero(3*nT,nn),-Jsl]),hstack([I,-I,zero(nn,nT)]),hstack([-I,-I,zero(nn,nT)])],format='csr');B=np.r_[rhs,vc,-off,off];c=np.r_[np.zeros(nn),np.full(nn,.015),np.full(nT,20.)]
 r=linprog(c,A_ub=M,b_ub=B,bounds=[tuple(v)for v in Bcur]+[(0,None)]*(nn+nT),method='highs',options={'time_limit':12})
 if not r.success:
  history.append({'it':it,'status':r.message,'hardCuts':len(hard)});print('LP_FAIL',it,r.message,flush=True);break
 direction=r.x[:nn].reshape(-1,3);new=None
 for ls in (1.,.5,.25,.125,.0625):
  P=Y.copy();P[mv]+=direction*ls;P,metrics=truecheck(P)
  if metrics['shapeViolations']or metrics['boneViolations']or metrics['hardViolations']:continue
  new=P;break
 if new is None:print('NO TRUE STEP',it,metrics,flush=True);history.append({'it':it,'status':'reject nonlinear','metrics':metrics});break
 # Compare exact actual contacts at every candidate, then guard newly separated source identities.
 trtag=f'{tag}-trial';(new*S).astype('<f4').tofile(D/'results'/f'{trtag}-{a:g}.f32')
 # quiet audit output to avoid log floods
 import contextlib,io
 with contextlib.redirect_stdout(io.StringIO()):
  aa=au.audit(a,trtag);comp=au.compare(a,trtag)
 bad=[];added=0;removed=0;pinBefore=int(isPinned.sum());currTarget={tuple(x[:2])for x in aa['rows']['v59TrapUpper']['newSourceSeparated']};pinNow=len(currTarget&priorTarget)
 for row in comp['rows']:
  k=row['muscle'];added+=len(row['added'])+len(row['higherDimension'])+len(row.get('sharedAdded',[]));removed+=len(row['removed'])
  for i,j in row['added']:bad.append((k,i,j))
  for i,j in row['higherDimension']:bad.append((k,i,j))
  if row.get('sharedAdded'):
   for i,j in row['sharedAdded']:
    sharedFrozen.update(map(int,F[i]));sharedFrozen.update(map(int,F[j]))
 newSrc=next(x for x in comp['rows']if x['muscle']=='v59TrapUpper');obj=(pinNow,newSrc['sourceSeparatedAfter'],added)
 row={'it':it,'trust':trust,'ls':ls,'obj':obj,'targetPinnedBefore':pinBefore,'targetPinnedAfter':pinNow,'allTrapSourceSeparatedBefore':newSrc['sourceSeparatedBefore'],'allTrapSourceSeparatedAfter':newSrc['sourceSeparatedAfter'],'newActualOrHigherDimOrShared':added,'removedActualAll':removed,'hardCuts':len(hard),'frozenShared':len(sharedFrozen),'metrics':metrics,'loss':float(contact(new)[2].sum()),'acceptedLossBefore':acceptedLoss,'sha':h((new*S).astype('<f4').tobytes())}
 history.append(row);print('ITER',it,obj,'removed',removed,'hard',len(hard),'shape',metrics['shapeViolations'],'bone',metrics['boneViolations'],'move',round(metrics['maxMoveMm'],4),flush=True)
 if added==0 and pinNow<pinBefore and newSrc['sourceSeparatedAfter']<=newSrc['sourceSeparatedBefore']:
  if best is None or tuple(obj)<tuple(best['obj']):
   best=row.copy();(new*S).astype('<f4').tofile(D/'results'/f'{tag}-{a:g}.f32')
 # trust iteration can start from candidate even if mutual fails, but next steps must repair cuts.
 for k,i,j in bad:add_cut(k,i,j,Y)
 if np.linalg.norm(new-Y)<1e-7:break
 # Shared-feature added may require rollback. Freeze from Q and re-start hard-cut solve when current is not clean.
 if not added and pinNow<=acceptedCount and newSrc['sourceSeparatedAfter']<=acceptedTotal and row['loss']<acceptedLoss-1e-7:
  Y=new;acceptedLoss=row['loss'];acceptedCount=pinNow;acceptedTotal=newSrc['sourceSeparatedAfter'];stagnant=0
 else:
  # No step accepted; retain last exact relative candidate, but newly found cuts remain.
  stagnant+=1
 if stagnant>=4:break
 if best is not None and best['targetPinnedAfter']==0:break
 (D/'results'/f'{tag}-{a:g}.json').write_text(json.dumps({'scope':__doc__,'angle':a,'tag':tag,'history':history,'best':best,'releaseReady':False},indent=2))
(D/'results'/f'{tag}-{a:g}.json').write_text(json.dumps({'scope':__doc__,'angle':a,'tag':tag,'history':history,'best':best,'releaseReady':False},indent=2))
