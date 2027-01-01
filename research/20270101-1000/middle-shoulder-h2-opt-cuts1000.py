"""Independent H2 middle shoulder gap proposal from exact unchanged H4 baseline. Preserve owner and boundary, prevent new bone/muscle interference and crease deterioration. Source-relative soft direction only; no forced bone coverage."""
from pathlib import Path
import numpy as np,json,hashlib,sys,itertools,subprocess,importlib.util,re,vtk,gzip,time
from scipy.sparse import coo_matrix,csr_matrix,vstack,hstack,eye
from scipy.optimize import linprog
import os
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0100');R=Path('/tmp/stock-midpoint0030');Q=Path('research/20270101-1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();base='middle-shoulder-h2-base1000';tag=sys.argv[1];trust=float(sys.argv[2]);ts=time.time()
P=D/(base+'-part');rec=json.load(open(P/'receipt.json'));z=np.load(G/(base+'.npz'));Y=z['field'];lo=z['lo'];n=z['n'];h=float(z['step']);T=z['referenceRotation'];N=len(Y);fixed=z['fixed'];active=z['free'];loc=np.full(N,-1,int);loc[active]=np.arange(len(active));nv=3*len(active);coord=np.indices(tuple(n)).reshape(3,-1).T
src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')]);exec(src[src.index('def tetra_edges('):src.index('def metrics(')])
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('base,_,_=evaluate(Y)')].split('def evaluate(Y):')[0])
def rd(p,t,sha,dim=3):
 b=Path(p).read_bytes();assert H(b)==sha;return np.frombuffer(b,t).reshape(-1,dim)
X=rd(P/'middle-source-mm.bin','<f8',rec['sourceMmSHA']);V=rd(P/'middle-decoded.bin','<f8',rec['decodedSHA'])/S;F=rd(P/'middle-faces.bin','<u4',rec['facesSHA']);pa=rd(P/'middle-parents.bin','<u4',rec['parentSHA'],1).ravel()
inside=((X>=lo-1e-9)&(X<=lo+h*(n-1)+1e-9)).all(1);j,w=weights(np.clip(X,lo,lo+h*(n-1)),lo,n,h);moved=inside&((loc[j]>=0)&(w>1e-12)).any(1);affected=np.flatnonzero(moved[F].any(1));assert inside[F[affected]].all();pts=np.unique(F[affected]);assert np.max(abs(np.einsum('ij,ijk->ik',w[inside],Y[j[inside]])-V[inside]))<1e-8
print('active',len(active),'affected faces',len(affected),'vertices',len(pts),'trust',trust,flush=True)
# Same-original-parent edges on baseline refined source sheet. Target source-planar
# creases near observed native visible witness coordinates.
patch=np.flatnonzero(inside[F].all(1));E=np.sort(F[patch][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);ef=np.repeat(np.arange(len(patch)),3);order=np.lexsort((E[:,1],E[:,0]));E=E[order];ef=ef[order];con=np.flatnonzero(np.all(E[1:]==E[:-1],axis=1));edges=E[con];adj=patch[np.c_[ef[con],ef[con+1]]];same=pa[adj[:,0]]==pa[adj[:,1]];edges=edges[same];adj=adj[same]
def normals(U):
 n0=np.cross(U[F[:,1]]-U[F[:,0]],U[F[:,2]]-U[F[:,0]]);return n0/np.linalg.norm(n0,axis=1)[:,None]
def angles(U):
 n0=normals(U);return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',n0[adj[:,0]],n0[adj[:,1]]),-1,1)))
a0=angles(V);srcAng=angles(X);assert srcAng.max(initial=0)<1e-4
# All selected source-near clavicle points, independently query the actual
# exact baseline nearest surface and select only movable, positive gap samples.
ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
r0=[x for x in json.load(gzip.open('research/20270101-0900/compact-shoulder-gap-guide0900.json.gz'))['shoulder'] if x['muscle']=='v59TrapMiddle'];bpts=np.array([x['bonePosedMm']for x in r0]);targetGap=np.array([x['softGapDiagnosticMm']for x in r0]);sourceReserve=np.maximum(-np.array([x['originalSignedDistanceMm']for x in r0]),0)
with nd.Mesh(V,F)as M:d,fi,bc,fl,_=M.query(bpts,threads=3)
baseGap=d.copy();baseFl=fl.copy();pointBase=np.einsum('ij,ijk->ik',bc,V[F[fi]]);sourcePoints=np.einsum('ij,ijk->ik',bc,X[F[fi]])
chosen=np.flatnonzero((d>targetGap)&(fl==0)&moved[F[fi]].any(1));assert len(chosen)>0
print('positive actual gaps with movable closest tissue',len(chosen),'of',len(r0),'median',float(np.median(d[chosen])),flush=True)
# Cosine derivative per vertex, aggregate all free-node directions.
def normg(t):
 u=t[1]-t[0];v=t[2]-t[0];n0=np.cross(u,v);L=np.linalg.norm(n0);return u,v,n0/L,L
def grad_cos(t,other):
 u,v,n0,L=normg(t);g=(other-(n0@other)*n0)/L;gb=np.cross(v,g);gc=np.cross(g,u);return np.array([-gb-gc,gb,gc])
def grad_edge(k):
 a,b=adj[k];i0,i1=F[a],F[b];A,B=V[i0],V[i1];n0=normg(A)[2];n1=normg(B)[2];ids=np.r_[i0,i1];g=np.r_[grad_cos(A,n1),grad_cos(B,n0)]
 nodes=j[ids].ravel();value=(w[ids,:,None]*g[:,None,:]).reshape(-1,3);uu=np.unique(nodes);agg=np.zeros((len(uu),3));np.add.at(agg,np.searchsorted(uu,nodes),value);out=np.zeros((N,3));out[uu]=agg;return out
obj=np.zeros((N,3));mids=[]
for k in sorted(chosen,key=lambda k:-(d[k]-targetGap[k])):
 src=sourcePoints[k]
 if any(np.linalg.norm(src-x)<.5 for x in mids):continue
 mids.append(src);jj,ww=weights(src[None,:],lo,n,h);ray=(bpts[k]-pointBase[k])/max(d[k],1e-10)
 for u,v0 in zip(jj[0],ww[0]):obj[u]+=v0*ray*min(5,d[k]-targetGap[k])
v=obj[active].ravel();v/=max(abs(v).max(initial=0),1e-12)
# Exact gate linear tangent at baseline, independent nonlinear check below.
ia,ib=tetra_edges(n);mark=loc>=0;aff=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));A=J(Y,ia[aff],ib[aff],h);vals,GJ=scalar(A,True);aa=loc[ia[aff]];bb=loc[ib[aff]]
g=GJ.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff)*7),9)
M0=coo_matrix((np.r_[g[la],-g[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,nv)).tocsr();rhs0=(vals-lim).ravel();assert rhs0.min(initial=0)>-1e-8;rhs0=np.maximum(rhs0,0);rhs0-=np.minimum(.00005,rhs0*.4)
rows=[];cols=[];vv=[];rhs=[]
def cut(nodes,ww,ax,bound):
 ids=loc[nodes];m=ids>=0
 if not m.any():return
 ci=(3*ids[m,None]+np.arange(3)).ravel();coef=(ww[m,None]*ax[None,:]).ravel();good=np.abs(coef)>1e-14
 if not good.any():return
 rows.extend([len(rhs)]*int(good.sum()));cols.extend(ci[good].tolist());vv.extend(coef[good].tolist());rhs.append(float(max(bound,0)))
def general_cut(vec,bound):
 vec=np.asarray(vec).ravel();ii=np.flatnonzero(abs(vec)>1e-13)
 if not len(ii):return
 rows.extend([len(rhs)]*len(ii));cols.extend(ii.tolist());vv.extend(vec[ii].tolist());rhs.append(float(max(bound,0)))
# Prevent first-order worsening of all source-planar >=10 degree creases in affected patch.
for k in np.flatnonzero((a0>=10)&moved[edges].any(1)):
 general_cut(-grad_edge(k)[active],0.)
# Smooth ambient displacement differences on axis neighbors.
for i in active:
 for ax in range(3):
  for sign in [-1,1]:
   c=coord[i].copy();c[ax]+=sign
   if np.any(c<0)or np.any(c>=n):continue
   k=np.ravel_multi_index(c,tuple(n))
   if mark[k] and k<i:continue
   for a in np.eye(3):
    cut(np.array([i,k]),np.array([1.,-1.]),a,trust*.65);cut(np.array([i,k]),np.array([-1.,1.]),a,trust*.65)
# Actual same 135 stock neighbors: exact close triangle separating axes for every
# baseline-separated triangle within maximum movement bound. Existing contacts
# are not hidden; exact post-audit compares source parent pairs.
sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones']
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")])
nearStats=[];nearBound=np.sqrt(3)*trust+1e-8
fd=G/(tag+'-affected.u32');F[affected].tofile(fd);vp=P/'middle-decoded.bin'
ndspec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(ndspec);ndspec.loader.exec_module(nd)
Eu=np.unique(np.sort(F[affected][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
Xc=np.vstack([X[pts],X[Eu].mean(1),X[F[affected]].mean(1)]);Yc=np.vstack([V[pts],V[Eu].mean(1),V[F[affected]].mean(1)]);jc,wc=weights(np.clip(Xc,lo,lo+h*(n-1)),lo,n,h);assert np.max(abs(np.einsum('ij,ijk->ik',wc,Y[jc])-Yc))<1e-7
bounds=[Yc.min(0)-nearBound,Yc.max(0)+nearBound];checks=[];sampleChecks=[]
def forward(label,MV,MF,rot,bp,br,sourceReserve):
 Q0=rot.inv().apply(Yc-bp)+br;sel=np.flatnonzero(((Q0>=MV.min(0)-nearBound)&(Q0<=MV.max(0)+nearBound)).all(1)); 
 if not len(sel):return
 with nd.Mesh(MV,MF)as M:
  d0,fi,bc,fl,_=M.query(Q0[sel],threads=3)
  if sourceReserve:ds,_,_,fls,_=M.query(Xc[sel],threads=3);reserve=np.maximum(-ds,0);bad=((fls!=0)&(abs(ds)>1e-6))|((fl!=0)&(abs(d0)>1e-6));threshold=.1;lim0=np.minimum(d0,-reserve-.085)
  else:reserve=np.zeros(len(sel));bad=(fl!=0)&(abs(d0)>1e-6);threshold=.005;lim0=np.minimum(d0,-.004)
 rel=Q0[sel]-np.einsum('ij,ijk->ik',bc,MV[MF[fi]]);L=np.linalg.norm(rel,axis=1);grad=rot.apply(rel/np.maximum(L[:,None],1e-30)*np.sign(d0)[:,None]);slack=d0-lim0;guard=np.flatnonzero((slack<nearBound)|bad);before=len(rhs)
 for k in guard:
  i=sel[k]
  if bad[k]or L[k]<1e-10:
   for ax in np.eye(3):cut(jc[i],wc[i],ax,0);cut(jc[i],wc[i],-ax,0)
  else:cut(jc[i],wc[i],-grad[k],slack[k])
 checks.append(dict(label=label,points=len(sel),cuts=len(rhs)-before,uncertain=int(bad.sum()),baseAdverse=int(((np.maximum(-d0,0)-reserve)>threshold).sum())))
 sampleChecks.append((label,MV,MF,rot,bp,br,sel,reserve,d0,bad,threshold))
for r in sr['source']:
 k=r['id']
 if k=='v59TrapMiddle':continue
 f=pose['files'][k];p0=R/f['name'];A=rd(p0,'<f4',f['sha']).astype(float)/S;qf=r['files']['faces'];p1=R/'reference'/qf['name'];AF=rd(p1,'<u4',qf['sha'])
 if np.any(A.min(0)>bounds[1])or np.any(A.max(0)<bounds[0]):continue
 out=G/(tag+'-'+k+'-near.u32');b=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(vp),str(fd),str(p0),str(p1),str(out),str(nearBound*S)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==b['exactCandidates'];out.unlink();start=len(rhs);protected=touched=0
 for aa0,bb0 in pairs:
  i=int(affected[aa0]);cc=int(bb0);ids=F[i];U=A[AF[cc]];gap,ax=sat(V[ids],U)
  if gap<=1e-9:touched+=1;continue
  bound=float((U@ax).min()-min(.2*gap,max(.05*gap,1e-8)))
  for x in ids:cut(j[x],w[x],ax,bound-float(V[x]@ax))
  protected+=1
 nearStats.append(dict(muscle=k,near=len(pairs),separated=protected,existingOrAmbiguous=touched,cuts=len(rhs)-start));print(nearStats[-1],flush=True)
 # Stock mesh may be open; uncertainty is held fixed, never treated as clearance.
 forward(k,A,AF,Rotation.identity(),np.zeros(3),np.zeros(3),False)
# Independently protect the exact simultaneous upper-trapezius candidate
# as well as ordinary stock neighbors, keeping baseline contacts visible.
up=D/'upper-lip-h6-100-0930-part';ur=json.load(open(up/'receipt.json'));ap=up/'trap-decoded.bin';af=up/'trap-faces.bin';UV=rd(ap,'<f8',ur['decodedSHA'])/S;UF=rd(af,'<u4',ur['facesSHA'])
if not(np.any(UV.min(0)>bounds[1])or np.any(UV.max(0)<bounds[0])):
 out=G/(tag+'-upper-candidate-near.u32');b=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(vp),str(fd),'f64:'+str(ap),str(af),str(out),str(nearBound*S)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==b['exactCandidates'];out.unlink();start=len(rhs);protected=touched=0
 for aa0,bb0 in pairs:
  ids=F[int(affected[aa0])];U=UV[UF[int(bb0)]];gap,ax=sat(V[ids],U)
  if gap<=1e-9:touched+=1;continue
  bound=float((U@ax).min()-min(.2*gap,max(.05*gap,1e-8)))
  for x in ids:cut(j[x],w[x],ax,bound-float(V[x]@ax))
  protected+=1
 nearStats.append(dict(muscle='upper-candidate',near=len(pairs),separated=protected,existingOrAmbiguous=touched,cuts=len(rhs)-start));print(nearStats[-1],flush=True)
 forward('upper-candidate',UV,UF,Rotation.identity(),np.zeros(3),np.zeros(3),False)
# All 82 original bones, actual measured135 rigid poses. 
atlas={a['id']:a for a in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({a['id']:a['file']for a in mm});assert len(bones)==82
boneLocal=[]
for name,fn in bones.items():
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==atlas[p.stem]['sha256'];rd0=vtk.vtkSTLReader();rd0.SetFileName(str(p));rd0.Update();o=rd0.GetOutput();vv0=vtk_to_numpy(o.GetPoints().GetData()).astype(float);B=np.c_[-(vv0[:,0]+14),1.7/S+vv0[:,2]-1341,vv0[:,1]+72+.08/S];BF=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
 rr=rig.get(name);rot=Rotation.from_quat(rr['q'])if rr else Rotation.identity();bp=np.asarray(rr['p'])/S if rr else np.zeros(3);br=np.asarray(rr['rest'])/S if rr else np.zeros(3);bp0=rot.apply(B-br)+bp
 if np.any(bp0.min(0)>bounds[1])or np.any(bp0.max(0)<bounds[0]):continue
 forward(name,B,BF,rot,bp,br,True);boneLocal.append((name,B,BF,rot,bp,br,bp0))
 print(checks[-1],flush=True)
# Preserve all source-linked upper shoulder gap witnesses near the patch.
# A sufficient linear enclosure of the exact nearest-point ball avoids loss
# of a prior verified source-gap witness. No forced coverage or new owner.
balls=[];pointBase=np.einsum('ij,ijk->ik',bc,V[F[fi]]);sourcePoints=np.einsum('ij,ijk->ik',bc,X[F[fi]])
for i,x in enumerate(r0):
 if not moved[F[fi[i]]].any():continue
 if fl[i]!=0 and abs(d[i])>1e-6:continue
 p=sourcePoints[i];jj,ww=weights(p[None,:],lo,n,h);rv0=bpts[i]-pointBase[i]
 rad=max(abs(float(d[i])),.005)if d[i]<0 else max(abs(float(d[i]))+.005,min(float(x['softGapDiagnosticMm']),abs(float(d[i]))+.04))
 assert np.linalg.norm(rv0)<=rad+1e-8;sl=rad*rad-float(rv0@rv0)
 for sign in itertools.product([-1.,1.],repeat=3):cut(jj[0],ww[0],-2*rv0+trust*np.asarray(sign),sl)
 balls.append((i,jj[0],ww[0],rv0,rad))
print('protected middle gap witness balls',len(balls),flush=True)
# Additional reciprocal bone points in local affected bounds. Compare candidate
# actual inward depth on identical world points; no result is inferred from LP.
recip=[]
with nd.Mesh(V,F)as U:
 for name,B,BF,rot,bp,br,bpos in boneLocal:
  sel=np.flatnonzero(((bpos[BF].min(1)<=bounds[1])&(bpos[BF].max(1)>=bounds[0])).all(1));FF=BF[sel];I=np.unique(FF);E=np.unique(np.sort(FF[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Q0=np.vstack([bpos[I],bpos[E].mean(1),bpos[FF].mean(1)]);Q0=Q0[((Q0>=bounds[0])&(Q0<=bounds[1])).all(1)]
  if not len(Q0):continue
  bd,bfi,bb,bfl,_=U.query(Q0,threads=3);keep=((bd<0)|(abs(bd)<=.005))&(bfl==0)&moved[F[bfi]].any(1);bc0=np.einsum('ij,ijk->ik',bb,V[F[bfi]]);src0=np.einsum('ij,ijk->ik',bb,X[F[bfi]])
  for i in np.flatnonzero(keep):
   jj,ww=weights(src0[i:i+1],lo,n,h);rv0=Q0[i]-bc0[i];rad=max(abs(float(bd[i])),.005);sl=rad*rad-float(rv0@rv0)
   for sign in itertools.product([-1.,1.],repeat=3):cut(jj[0],ww[0],-2*rv0+trust*np.asarray(sign),sl)
  recip.append((name,Q0,bd,bfl));print('reciprocal',name,len(Q0),int(keep.sum()),flush=True)
M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();rhs=np.asarray(rhs);keep=rhs<np.asarray(abs(M1).sum(1)).ravel()*trust+1e-9;M1=M1[keep];rhs=rhs[keep]
keep=rhs0<np.asarray(abs(M0).sum(1)).ravel()*trust+1e-9;M0=M0[keep];rhs0=rhs0[keep];I=eye(nv,format='csr');history=[]
def nonlinear_material_cuts(dd):
 A=J(Y+dd,ia[aff],ib[aff],h);values,grad=scalar(A,True)
 bad=values<lim+1e-7
 if not bad.any():return csr_matrix((0,nv)),np.empty(0),0
 gg=grad.transpose(0,1,3,2).reshape(-1,9)/h
 M=coo_matrix((np.r_[gg[la],-gg[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,nv)).tocsr()
 rr0=(values-lim-1e-7).ravel()+M@dd[active].ravel()
 choose=bad.ravel()&(rr0>=0)
 return M[choose],rr0[choose],int(bad.sum())
for it in range(8):
 A=vstack([M0,M1],format='csr');B=np.r_[rhs0,rhs];Z=csr_matrix((A.shape[0],nv));mat=vstack([hstack([A,Z]),hstack([I,-I]),hstack([-I,-I])],format='csr')
 print('LP',it,mat.shape,mat.nnz,'objective norm',np.linalg.norm(v),flush=True)
 ans=linprog(np.r_[-v,np.full(nv,.002)],A_ub=mat,b_ub=np.r_[B,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':90,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
 if not ans.success:break
 dd=np.zeros_like(Y);dd[active]=ans.x[:nv].reshape(-1,3)
 C,CR,near=nonlinear_material_cuts(dd);history.append(dict(iteration=it,newMaterialCuts=len(CR),nearOrViolating=near));print(history[-1],flush=True)
 if not len(CR):break
 M1=vstack([M1,C],format='csr');rhs=np.r_[rhs,CR]
summary=dict(scope=__doc__,base=base,trust=trust,active=len(active),affectedFaces=len(affected),targetGaps=len(chosen),targetDistinct=len(mids),nearStats=nearStats,forward=checks,balls=len(balls),solver=str(ans.message),nonlinearCuts=history,trials=[],releaseReady=False)
if ans.success:
 dd=np.zeros_like(Y);dd[active]=ans.x[:nv].reshape(-1,3)
 for alpha in [1,.75,.5,.25,.125]:
  U=Y+alpha*dd;bad=scalar(J(U,ia,ib,h))<lim;matbad=int(bad.any(1).sum())
  W=V.copy();W[inside]=np.einsum('ij,ijk->ik',w[inside],U[j[inside]])
  av=angles(W)
  with nd.Mesh(W,F)as C:dCand,_,_,flCand,_=C.query(bpts,threads=3)
  improve=float(np.mean(baseGap[chosen]-dCand[chosen]));worse=int((((av-a0)>1)&(a0>=10)).sum())
  results=[];U0=np.einsum('ij,ijk->ik',wc,U[jc])
  if matbad==0 and improve>1e-4:
   for label,MV,MF,rot,bp,br,sel,reserve,d0,unc0,threshold in sampleChecks:
    p0=rot.inv().apply(U0[sel]-bp)+br
    with nd.Mesh(MV,MF)as M:d1,_,_,fl1,_=M.query(p0,threads=3)
    unc=((fl1!=0)&(abs(d1)>1e-6));depth0=np.maximum(-d0,0)-reserve;depth1=np.maximum(-d1,0)-reserve
    fail=int((depth1>np.maximum(depth0,threshold)+1e-6).sum());results.append({'label':label,'newOrWorsened':fail,'newUncertainty':int((unc&~unc0).sum())})
   with nd.Mesh(W,F)as M:
    for label,P0,d0,fl0 in recip:
     d1,_,_,fl1,_=M.query(P0,threads=3);depth0=np.maximum(-d0,0);depth1=np.maximum(-d1,0);results.append({'label':'reciprocal-'+label,'newOrWorsened':int((depth1>np.maximum(depth0,.005)+1e-6).sum()),'newUncertainty':int(((fl1!=0)&(abs(d1)>1e-6)&~((fl0!=0)&(abs(d0)>1e-6))).sum())})
    d1,_,_,fl1,_=M.query(bpts,threads=3);fail=int(((d1>np.maximum(baseGap,targetGap)+.005001)|(np.maximum(-d1,0)-sourceReserve>np.maximum(np.maximum(-baseGap,0)-sourceReserve,.1)+1e-6)).sum());results.append({'label':'all171selectedGap','newOrWorsened':fail,'newUncertainty':int(((fl1!=0)&(abs(d1)>1e-6)&~((baseFl!=0)&(abs(baseGap)>1e-6))).sum())})
  row=dict(alpha=alpha,materialBad=matbad,targetMeanGapImprovementMm=improve,oldCreasesWorsenedGT1=worse,newGT20=int(((a0<=20)&(av>20)).sum()),newGT30=int(((a0<=30)&(av>30)).sum()),maxNodeShiftMm=float(np.linalg.norm(alpha*dd,axis=1).max()),sampleChecks=results);summary['trials'].append(row);print('TRIAL',row,flush=True)
  if matbad==0 and improve>1e-4 and worse==0 and row['newGT20']==row['newGT30']==0 and results and not any(x['newOrWorsened']or x['newUncertainty']for x in results):
   kw={k:z[k]for k in z.files};kw['field']=U;assert np.array_equal(U[fixed],Y[fixed]);f=G/(tag+'.npz');np.savez_compressed(f,**kw);summary.update(acceptedNumericalOnly=True,fieldSHA=H(U.tobytes()),fileSHA=H(f.read_bytes()),targetMeanGapImprovementMm=improve);break
summary.setdefault('acceptedNumericalOnly',False);(Q/(tag+'-optimization.json')).write_text(json.dumps(summary,indent=2));print('RESULT',summary['acceptedNumericalOnly'],time.time()-ts,flush=True)
