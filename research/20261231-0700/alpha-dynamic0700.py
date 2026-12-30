"""Visible middle-deltoid high-angle source-ID surface correction with sparse guarded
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
from contact_target0700 import ContactGuard
import osqp
from scipy.sparse import diags,csc_matrix,kron
import vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy,numpy_to_vtkIdTypeArray
D=Path('work0330');R=Path('/tmp/stock-trap-high0330/reference');O=Path('work0700/results');prev=Path('work0430/results');A=D/'payload';S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1);targetTag=sys.argv[1];spacing=float(sys.argv[2]);mode=sys.argv[3];tag=f'alpha-dynamic-{targetTag}-{spacing:g}-{mode}';a=135;keys=['v60DeltMid'];xs=[];qs=[];cs=[];fs=[];regions=[];beg=0
for k in keys:
 x=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float)/S;q=np.fromfile(R.parent/f'{k}-135.f32','<f4').reshape(-1,3).astype(float)/S;f=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4');c=((w==0)|(w==1));xs.append(x);qs.append(q);cs.append(c);fs.append(f+beg);regions.append(slice(beg,beg+len(x)));beg+=len(x)
X=np.concatenate(xs);Q=np.concatenate(qs);C=np.concatenate(cs);F=np.concatenate(fs);E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);le=N(X[E[:,1]]-X[E[:,0]]);area=lambda T:np.cross(T[:,1]-T[:,0],T[:,2]-T[:,0]);ar0=N(area(X[F]));metrics=lambda V:(N(V[E[:,1]]-V[E[:,0]])/le,N(area(V[F]))/ar0)
e,a0=metrics(Q);badE=(e<.5)|(e>2);badA=(a0<.5)|(a0>2)
ref=json.load(open('work0600/results/deltoid-stock-and-raw0600.json'));visible=np.array(ref['visibleBadSourceIDs'],int);target=visible[badA[visible]];seed=np.unique(F[target]);seed=seed[~C[seed]];print('VISIBLE_TARGET',len(target),'vertices',len(seed),flush=True)

ct=json.load(open('work0630/results/contour-target0630.json'));cw=np.zeros(len(X));xx={int(k):float(v)for k,v in ct['targetVertexWeights'].items()};cw[list(xx)]=list(xx.values());right=np.array(ct['rightVector'])
Ytarget=np.fromfile(O/f'v60DeltMid-{targetTag}-135.f32','<f4').reshape(-1,3).astype(float)/S;dv=Ytarget-Q;dist=cKDTree(X[np.flatnonzero(cw)]).query(X)[0]
active=np.flatnonzero((~C)&(N(dv)>.0005)&(dist<spacing));ix=np.full(len(Q),-1,int);ix[active]=np.arange(len(active));ee=E[(ix[E]>=0).any(1)];ff=F[(ix[F]>=0).any(1)];ei=np.flatnonzero((ix[E]>=0).any(1));fi=np.flatnonzero((ix[F]>=0).any(1));le0=le[ei];ar00=ar0[fi];n=3*len(active);Bdim=3
CG=ContactGuard(Q,F,ix,S,D,O,targetTag=targetTag)
# Scalar source-ID weights multiply the verified target displacement (one
# coefficient per source vertex). Exact pins and outside support unchanged.
nn=len(active);Amap=csr_matrix((dv[active].ravel(),(np.arange(3*nn),np.repeat(np.arange(nn),3))),shape=(3*nn,nn));print('ALPHA',tag,nn,'target displacement',float(N(dv[active]).max()),'planes',len(CG.cuts),flush=True)
print('DIRECT PATCH',tag,'vars',n,'active',len(active),'faces',len(ff),'target',len(target),flush=True)
# Sparse graph displacement regularizer. An edge crossing patch boundary
# penalizes displacement of its moving endpoint. Valence not a volume claim.
rr=[];cc=[];vv=[]
for j,e in enumerate(ee):
 for i,sgn in [(e[0],1),(e[1],-1)]:
  if ix[i]<0:continue
  for k0 in range(3):rr.append(3*j+k0);cc.append(3*ix[i]+k0);vv.append(sgn)
DG=csr_matrix((vv,(rr,cc)),shape=(3*len(ee),n));nD=DG.shape[0]
def basis(V):return eye(n,format='csr')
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
 v=vtk_to_numpy(basepoly.GetPoints().GetData()).astype(float);lo=v.min(0);hi=v.max(0);bq=rot.inv().apply(q0-off)+rest;sel=np.flatnonzero(((bq>=lo-max(5.,N(dv[active]).max()+2))&(bq<=hi+max(5.,N(dv[active]).max()+2))).all(1))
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
def flow(V,coef,steps=1):
 Y=V.copy();Y[active]+=coef.reshape(-1,3);Y=(Y*S).astype('<f4').astype(float)/S;assert np.array_equal(Y[C],Q[C]);return Y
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

V=Q.copy();old=metr(V);bm,am,_,ns=bonevalues(V);initial={**old,**vismetrics(V),'bones':bone_report(bm,am,ns)};print('INITIAL',initial,flush=True)
g0=geom(Q);loG=np.minimum(.5,g0);hiG=np.maximum(2.,g0);targetRows=np.r_[np.zeros(len(ee),bool),np.isin(fi,target)]
# Coherent scalar weights across actual source edges and exact zero outside.
rr=[];cc=[];vv=[]
for j,e0 in enumerate(ee):
 for i,s0 in [(e0[0],1),(e0[1],-1)]:
  if ix[i]>=0:rr.append(j);cc.append(ix[i]);vv.append(s0)
Dalpha=csr_matrix((vv,(rr,cc)),shape=(len(ee),nn))
# Prefer the real contour targets, but maintain a coherent broader patch.
mags=N(dv[active]);ww=.025+.08*np.minimum(mags,6)/6;wv=cw[active];wv/=max(wv.max(initial=0),1e-9);inner=-(dv[active]@right);ww+=5*np.maximum(inner,0)*np.sqrt(wv)
Hmat=(diags(ww+.015)+.25*(Dalpha.T@Dalpha)).tocsc()
# Projection target is 1 for all supported free vertices.
alpha=np.zeros(nn);oldValue=0.;hist=[];cuts=set();shapeCuts=set();stale=0;I=eye(nn,format='csr')
resume=json.load(open(sys.argv[4]));assert resume['activeIDs']==active.tolist();alpha=np.array(resume['alpha']);CG.lock.update(resume['locked'])
for ev in resume['contactEvents']:
 for k,i,j,ty,old in ev.get('newOrIncreased',[]):
  if old is None:CG.addcut(k,i,j)

def getV(alpha):
 Y=Q.copy();Y[active]+=dv[active]*alpha[:,None];Y=(Y*S).astype('<f4').astype(float)/S;assert np.array_equal(Y[C],Q[C]);return Y
def merit(alpha):
 return float(ww@alpha-.5*alpha@(Hmat@alpha))
oldValue=merit(alpha);CG.reference=getV(alpha);assert CG.check(CG.reference)==([],[]);CG.reanchor(CG.reference)
for it in range(24):
 V=getV(alpha);g,Jg=geom(V,True);Jg=Jg@Amap;bm,am,Jb,ns=bonevalues(V,True);Jb=Jb@Amap
 trust=.08 if it<5 else .16;vg=np.r_[g-loG,hiG-g];G=vstack([Jg,-Jg]);rn=np.asarray(abs(G).sum(1)).ravel();hard=(rn>0)&(vg<rn*trust+.01);vg=np.maximum(vg,0);vg-=np.minimum(vg,.00015)
 if shapeCuts:
  si=np.array(sorted(shapeCuts),int);hard[si]=rn[si]>0
 br=np.asarray(abs(Jb).sum(1)).ravel();bh=(br>0)&(bm<br*trust+.03);reserve=np.minimum(np.maximum(bm,0),.002)
 if cuts:
  ci=np.array(sorted(cuts),int);bh[ci]=br[ci]>0
 CP,cr=CG.matrix(V);CP=CP@Amap;CP=CP.tocsr();CPr=np.asarray(abs(CP).sum(1)).ravel();cm=(CPr>0)
 M=vstack([-G[hard],-Jb[bh],CP[cm]],format='csr');rhs=np.r_[vg[hard],bm[bh]-reserve[bh],cr[cm]]
 # A zero step is feasible at each accepted iterate; contact cuts use
 # reference at last valid stock-relative pose.
 norm=np.maximum(1.,np.maximum(np.asarray(abs(M).max(axis=1).toarray()).ravel(),np.abs(rhs)));M=M.multiply(1/norm[:,None]).tocsr();rhs=rhs/norm
 lower=-np.minimum(trust,alpha);upper=np.minimum(trust,1-alpha)
 if CG.lock:
  aidx=np.array([ix[i]for i in CG.lock if ix[i]>=0],int);lower[aidx]=upper[aidx]=0
 # sparse TV-regularized linear programming; no relaxed guard.
 nd=Dalpha.shape[0];DI=eye(nd,format='csr');MM=vstack([hstack([M,csr_matrix((M.shape[0],nd))]),hstack([Dalpha,-DI]),hstack([-Dalpha,-DI])],format='csr')
 BR=np.r_[rhs,-Dalpha@alpha,Dalpha@alpha];obj=np.r_[Hmat@alpha-ww,np.full(nd,.12)]
 res=linprog(obj,A_ub=MM,b_ub=BR,bounds=list(zip(lower,upper))+[(0,None)]*nd,method='highs-ipm',options={'time_limit':45,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
 if not res.success:print('LPFAIL',it,res.message,flush=True);break
 class Sol:pass
 sol=Sol();sol.x=res.x[:nn];print('LP',it,res.message,'linear residual',float(np.max(M@sol.x-rhs)),'zero residual',float(np.max(-rhs)),'constraints',M.shape[0],'planes',len(CG.cuts),flush=True)
 chosen=False
 for step in (1.,.5,.25,.125,.0625,.03125):
  t=np.clip(alpha+step*sol.x,0,1);Y=getV(t);gg=geom(Y);ns0=np.flatnonzero((gg<loG-1e-5)|(gg>hiG+1e-5));ne=np.flatnonzero(((gg<.5)|(gg>2))&((g0>=.5)&(g0<=2)));mb,ma,_,labels=bonevalues(Y);viol=np.flatnonzero(mb<-1e-6);newAbs=np.flatnonzero((am>=0)&(ma<0));rr={**metr(Y),**vismetrics(Y)};value=merit(t)
  if not len(ns0)and not len(ne)and not len(viol)and not len(newAbs)and value>oldValue+1e-6:
   bc,uc=CG.check(Y);print('EXACT_CONTACT',it,step,len(bc),len(uc),flush=True)
   if not bc and not uc:
    alpha=t;oldValue=value;CG.reference=Y;CG.reanchor(Y);rr.update(merit=value,contourWeightedMm=float(np.sum(cw[active]*((Y[active]-Q[active])@right))/max(cw[active].sum(),1e-9)),weightedAlpha=float(ww@alpha),maxAlpha=float(alpha.max()),bones=bone_report(mb,ma,labels),step=step,iteration=it);hist.append(rr);chosen=True;print('ACCEPT',it,step,rr,flush=True);break
   CG.refine(bc,uc);CG.events.append({'it':it,'step':step,'newOrIncreased':bc,'unresolved':uc})
  if step<=.125 and len(ns0):
   for r0 in ns0:
    vs=ee[r0]if r0<len(ee)else ff[r0-len(ee)];CG.lock.update(int(v)for v in vs if ix[v]>=0)
  if step>=.125:
   shapeCuts.update(map(int,ns0[gg[ns0]<loG[ns0]]));shapeCuts.update(map(int,len(g)+ns0[gg[ns0]>hiG[ns0]]));cuts.update(map(int,viol));cuts.update(map(int,newAbs))
  print('REJECT',it,step,'shape',len(ns0),'new',len(ne),'bone',len(viol),'newAbs',len(newAbs),'merit',round(value,5),'visible',rr['visibleBad'],'maxMove',round(rr['maxMoveMm'],3),flush=True)
 if chosen:
  stale=0;P=(getV(alpha)*S).astype('<f4');P.tofile(O/f'v60DeltMid-{tag}-135.f32');(O/f'{tag}.json').write_text(json.dumps({'scope':'Stock-relative scalar alpha target correction with exact contact cuts and all-bone guards; not continuous or volumetric proof.','tag':tag,'targetTag':targetTag,'activeIDs':active.tolist(),'alpha':alpha.tolist(),'contactPlanes':len(CG.cuts),'locked':sorted(CG.lock),'contactEvents':CG.events,'initial':initial,'history':hist,'final':hist[-1],'candidateSHA':H(P.tobytes()),'releaseReady':False},indent=2))
 else:
  stale+=1
  if stale>=6:break
if not hist:(O/f'{tag}.json').write_text(json.dumps({'scope':'No accepted iteration','tag':tag,'initial':initial,'history':hist,'contactEvents':CG.events,'releaseReady':False},indent=2))
print('FINAL',tag,oldValue,len(hist),hist[-1]if hist else initial,flush=True)
