"""Spatial attenuation of a material-feasible H6 shared-chart diagnostic
bone guide. Preserve original true owner supports and fixed nonlocal
posterior support. Use independent actual child-pair separation witnesses
relative to exact common baseline, never treat baseline's existing
positive contacts as allowed production geometry. Exact independent
material/shape/owner/contact/bone and actual display still mandatory."""
from pathlib import Path
import numpy as np,json,gzip,sys,itertools,time,hashlib,importlib.util,vtk,os
from scipy.sparse import coo_matrix,vstack,eye
from scipy.optimize import linprog,minimize
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid2130');R=Path('/tmp/stock-component1000');G.mkdir(exist_ok=True);S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
base='shared-preserve-post2100-h6-snapshot200-clusterrepair2100-polish2100';guide='shared-preserve-boneguide2100-h6-diagnostic80-localpolish2100-nonlinear2100';proposals=sys.argv[1:]or[guide];outtag='mid-contact-atten2130-'+str(len(proposals))
a=np.load(D/(base+'.npz'));b=np.load(D/(guide+'.npz'))
for k in ['lo','n','step','referenceRotation','pinScapula','pinHumerus','posteriorFrozenNodes']:assert np.array_equal(a[k],b[k])
Y=a['field'];d=b['field']-Y;n=a['n'];h=float(a['step']);T=a['referenceRotation'];N=len(Y);owners=np.union1d(a['pinScapula'],a['pinHumerus']);release=b['locallyReleasedPosteriorNodes'];fixed=np.union1d(owners,np.setdiff1d(a['posteriorFrozenNodes'],release));assert np.array_equal(Y[fixed],b['field'][fixed]);active=np.flatnonzero(np.any(d!=0,axis=1));ix=np.full(N,-1,int);ix[active]=np.arange(len(active));assert not np.intersect1d(active,fixed).size
src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')]);exec(src[src.index('def tetra_edges('):src.index('def metrics(')]);ia,ib=tetra_edges(n)
src=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(src[src.index('def met('):src.index('def proj(')])
P=D/(base+'-parts');Q=D/(guide+'-parts')
mid=np.fromfile(P/'v60DeltMid-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(P/'v60DeltMid-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(P/'v60DeltMid-parents.bin','<u4');m0=np.fromfile(P/'v60DeltMid-decoded.bin','<f8').reshape(-1,3)/S;m1=np.fromfile(Q/'v60DeltMid-decoded.bin','<f8').reshape(-1,3)/S
assert np.array_equal(F,np.fromfile(Q/'v60DeltMid-faces.bin','<u4').reshape(-1,3));j,w=weights(mid,a['lo'],n,h);dd=np.einsum('ij,ijk->ik',w,d[j]);assert np.max(np.abs(m0+dd-m1))<2e-9
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);st=next(x for x in sr['source']if x['id']=='v60DeltAnt')
def read(path,q,typ):
 raw=(path/q['name']).read_bytes();assert H(raw)==q['sha'];return np.frombuffer(raw,typ).reshape(-1,3)
V=read(R,pose['files']['v60DeltAnt'],'<f4').astype(float)/S;FA=read(R/'reference',st['files']['faces'],'<u4')
# The exact witness ledger contains one representative actual child per source parent.
# Expand to every broad candidate child pair belonging to the newly hit parent pairs.
old=json.load(gzip.open(P/'v60DeltMid--v60DeltAnt-ledger.json.gz'));oldset={(q['parentA'],q['parentB'])for q in old['witnesses']}
rv=[];cv=[];vs=[];rhs=[];cutRows=[];allchild=set();parents=set()
def addrow(nodes,coeff,lim):
 v=ix[nodes];m=(v>=0)&(np.abs(coeff)>1e-15)
 if not m.any():return
 rv.extend([len(rhs)]*int(m.sum()));cv.extend(v[m].tolist());vs.extend(coeff[m].tolist());rhs.append(float(lim))
def sat(T0,U):
 ea=T0[[1,2,0]]-T0;eb=U[[1,2,0]]-U;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.r_[na[None,:],nb[None,:],np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)]
 ln=np.linalg.norm(ax,axis=1);ax=ax[ln>1e-12]/ln[ln>1e-12,None];A=T0@ax.T;B=U@ax.T;g1=B.min(0)-A.max(0);g2=A.min(0)-B.max(0);z=int(np.argmax(np.r_[g1,g2]));sgn=1 if z<len(ax)else-1;ind=z%len(ax);gap=float(g1[ind]if sgn==1 else g2[ind]);return gap,ax[ind]*sgn
for tag in proposals:
 Q0=D/(tag+'-parts');r=json.load(gzip.open(Q0/'v60DeltMid--v60DeltAnt-ledger.json.gz'));new={(q['parentA'],q['parentB'])for q in r['witnesses']}-oldset;parents|=new
 pairs=np.fromfile(Q0/'v60DeltMid--v60DeltAnt-pairs.u32','<u4').reshape(-1,2)
 for i,k in pairs:
  i,k=int(i),int(k);p=int(pa[i]);key=(i,k)
  if (p,k) not in new or key in allchild:continue
  allchild.add(key);A0=m0[F[i]];B0=V[FA[k]];gap,ax=sat(A0,B0)
  if gap<=1e-9:
   cutRows.append(dict(child=i,ant=k,parent=p,gap=gap,cut=False));continue
  bound=float((B0@ax).min()-min(.2*gap,max(.05*gap,1e-7)))
  for q in F[i]:
   q=int(q);addrow(j[q],w[q]*(d[j[q]]@ax),bound-float(m0[q]@ax))
  cutRows.append(dict(child=i,ant=k,parent=p,gap=gap,cut=True))
print('witness cuts',len(parents),len(allchild),len(rhs),'nonseparated numeric',sum(not q['cut']for q in cutRows),flush=True)
# Need baseline vertices to keep actual separation in exact gates, not claim
# a numerical SAT margin is an exact certificate. Spatial attenuation smooth.
edges=np.unique(np.sort(np.c_[ia.ravel(),ib.ravel()],axis=1),axis=0);ea,eb=edges[:,0],edges[:,1];mm=(ix[ea]>=0)&(ix[eb]>=0);coord=np.indices(tuple(n)).reshape(3,-1).T;mm&=(np.abs(coord[ea]-coord[eb]).sum(1)==1)
taper=float(os.environ.get('TAPER','.30'))
for i,k in zip(ea[mm],eb[mm]):addrow(np.array([i,k]),np.array([1.,-1.]),taper);addrow(np.array([k,i]),np.array([1.,-1.]),taper)
# Source-point bone severity improvement objective, plus small displacement
# preference. Exact all82 numerical bounds still evaluated independently.
rig=pose['meta']['bones'];atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']};sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
weight=np.zeros(len(mid));rows=[]
for bone,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl')]:
 path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==idmap[fn[:-4]]['sha256'];rr=vtk.vtkSTLReader();rr.SetFileName(str(path));rr.Update();r0=rr.GetOutput();vv=vtk_to_numpy(r0.GetPoints().GetData()).astype(float);B0=np.c_[-(vv[:,0]+14),1.7/S+vv[:,2]-1341,vv[:,1]+72+.08/S];BF=vtk_to_numpy(r0.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(r0);q=rig[bone];rot=Rotation.from_quat(q['q']);bp=np.asarray(q['p'])/S;br=np.asarray(q['rest'])/S;a0=rot.inv().apply(m0-bp)+br;a1=rot.inv().apply(m1-bp)+br;lo=B0.min(0);hi=B0.max(0);sel=((np.minimum(a0,a1)<=hi)&(np.maximum(a0,a1)>=lo)).all(1);ks=np.flatnonzero(sel);M=nd.Mesh(B0,BF);ds,*_=M.query(mid[ks],threads=4);d0,*_=M.query(a0[ks],threads=4);d1,*_=M.query(a1[ks],threads=4);M.close();reserve=np.maximum(-ds,0);err0=np.maximum(np.maximum(-d0,0)-reserve-.1,0);err1=np.maximum(np.maximum(-d1,0)-reserve-.1,0);g=np.maximum(err0**2-err1**2,0);weight[ks]+=g;rows.append(dict(bone=bone,baseSeverity=float(err0@err0),guideSeverity=float(err1@err1),improvementWeight=float(g.sum())))
gain=np.bincount(j.ravel(),weights=(weight[:,None]*w).ravel(),minlength=N);norm=np.linalg.norm(d,axis=1);gain=gain[active]/max(1e-12,gain[active].mean())+.12*norm[active]/max(1e-12,norm[active].mean())+.015
AA=coo_matrix((vs,(rv,cv)),shape=(len(rhs),len(active))).tocsr();rh=np.asarray(rhs);assert rh.min(initial=0)>-1e-8
upper=np.ones(len(active));hist=[];best=Y.copy();bestA=0.;nmax=int(os.environ.get('ATTEN_ITERS','65'))
def material(U):
 A0=J(U,ia,ib,h);sv=np.linalg.svd(A0,compute_uv=False);det=np.linalg.det(A0);ar0=sv[:,1]*sv[:,2];ar1=sv[:,0]*sv[:,1];M=T.T@A0;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0]
 bad=np.flatnonzero((sv[:,2]<.5)|(sv[:,0]>2)|(det<.5)|(det>2)|(ar0<.5)|(ar1>2)|(ev<.005));return bad

# Obtain best contact-constrained guide first, then repair scalar material
# constraints in alpha space without invalidating any cut.
opt=linprog(-gain,A_ub=AA,b_ub=rh,bounds=[(0,1)]*len(active),method='highs',options={'time_limit':60})
assert opt.success
alpha0=opt.x.copy();alpha=alpha0.copy();bestAlpha=None;gain0=float(gain@alpha/gain.sum());print('initial contact-constrained gain',gain0,flush=True)
# Borrow independently tested material derivative formula.
src=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(src[src.index('def scalar('):src.index('base,_,_=evaluate(Y)')])
Ybase=Y.copy()
def field(v):
 q=np.zeros(N);q[active]=v;return Ybase+q[:,None]*d
def ev(v):
 U=field(v);A0=J(U,ia,ib,h);vals=scalar(A0);err=np.maximum(lim-vals,0);return (int((err>0).any(1).sum()),float(np.sum(err*err)),float(err.max(initial=0))),vals,err
key,val,err=ev(alpha);print('initial material',key,flush=True)
best=alpha.copy();bestKey=key;trust=.2
for it in range(1,21):
 key,var,err=ev(alpha);bad=np.flatnonzero((err>0).any(1));assert np.max(AA@alpha-rh,initial=0)<1e-7
 if 0<len(bad)<=6:
  # Full nonlinear local alpha repair (contact inequalities remain linear).
  near=np.unique(np.r_[ia[bad].ravel(),ib[bad].ravel()]);mask=np.zeros(N,bool);mask[near]=True
  ring=np.flatnonzero(mask[ia].any(1)|mask[ib].any(1));nodes=np.intersect1d(np.unique(np.r_[ia[ring].ravel(),ib[ring].ravel()]),active);cols=ix[nodes];loc=np.full(N,-1,int);loc[nodes]=np.arange(len(nodes));mask[:]=False;mask[nodes]=True;aff=np.flatnonzero(mask[ia].any(1)|mask[ib].any(1));u0=field(alpha);v0=scalar(J(u0,ia[aff],ib[aff],h));slack0=v0-lim
  # Small nonlinear constraints including nearby material boundary.
  sel=np.flatnonzero((slack0<.08).ravel());target=np.tile(lim,(len(aff),1))+np.where(slack0<0,2e-5,np.minimum(np.maximum(slack0,0)*.2,2e-5));target=target.ravel()[sel]
  aa=ia[aff];bb=ib[aff];nvar=len(nodes);C=AA[:,cols].tocsr();cm=np.asarray(abs(C).sum(1)).ravel()>0;C=C[cm].toarray();cr=np.maximum((rh-AA@alpha)[cm],0.);cache=[None,None,None]
  def nonlinear(q):
   if cache[0]is not None and np.array_equal(cache[0],q):return cache[1:]
   t=alpha.copy();t[cols]+=q;B=J(field(t),ia[aff],ib[aff],h);v,GJ=scalar(B,True);GG=GJ.transpose(0,1,3,2);g1=-np.einsum('tcij,tij->tci',GG,d[aa])/h;g2=np.einsum('tcij,tij->tci',GG,d[bb])/h;la=np.broadcast_to((loc[aa]>=0)[:,None,:],g1.shape);lb=np.broadcast_to((loc[bb]>=0)[:,None,:],g2.shape);ca=np.broadcast_to(loc[aa][:,None,:],g1.shape);cb=np.broadcast_to(loc[bb][:,None,:],g2.shape);rv=np.repeat(np.arange(len(aff)*7),3)
   jac=np.zeros((len(aff)*7,nvar));np.add.at(jac,(rv[la.ravel()],ca[la]),g1[la]);np.add.at(jac,(rv[lb.ravel()],cb[lb]),g2[lb]);cache[:]=[q.copy(),v.ravel()[sel]-target,jac[sel]];return cache[1:]
  if nvar<=450:
   q=minimize(lambda q:float(q@q),np.zeros(nvar),jac=lambda q:2*q,method='SLSQP',bounds=list(zip(np.maximum(-.12,-alpha[cols]),np.minimum(.12,1-alpha[cols]))),constraints=[{'type':'ineq','fun':lambda q:nonlinear(q)[0],'jac':lambda q:nonlinear(q)[1]},{'type':'ineq','fun':lambda q:cr-C@q,'jac':lambda q:-C}],options={'maxiter':80,'ftol':1e-11})
   t=alpha.copy();t[cols]+=q.x;kk,*_=ev(t);cut=float(np.max(AA@t-rh,initial=0));print('nonlinear-alpha',it,kk,'cut',cut,'success',q.success,flush=True)
   if cut<1e-7 and (kk[0],kk[1])<(bestKey[0],bestKey[1]):best=t.copy();bestKey=kk;alpha=t.copy()
   if kk[0]==0 and cut<1e-7:best=t.copy();bestKey=kk;break

 key,var,err=ev(alpha);bad=np.flatnonzero((err>0).any(1))
 if not len(bad):best=alpha.copy();bestKey=key;break
 # Local cluster of worst material violation, expands every third step.
 top=bad[np.argsort(-(err[bad]**2).sum(1))];pick=top[min((it-1)%5,len(top)-1)]
 center=coord[np.r_[ia[pick],ib[pick]]].mean(0);radius=2.6 if it%3 else 4.5
 nodes=np.intersect1d(np.flatnonzero(np.max(np.abs(coord-center),axis=1)<=radius),active);cols=ix[nodes];loc=np.full(N,-1,int);loc[nodes]=np.arange(len(nodes))
 if not len(nodes):continue
 mark=np.zeros(N,bool);mark[nodes]=True;aff=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));U=field(alpha);A0=J(U,ia[aff],ib[aff],h);vals,GG=scalar(A0,True)
 # derivative scalar per edge endpoint alpha through fixed guide delta.
 aa=ia[aff];bb=ib[aff];GG=GG.transpose(0,1,3,2);g1=np.einsum('tcij,tij->tci',GG,d[aa])/h;g2=-np.einsum('tcij,tij->tci',GG,d[bb])/h
 # -gradient delta <= value - lower
 la=np.broadcast_to((loc[aa]>=0)[:,None,:],g1.shape);lb=np.broadcast_to((loc[bb]>=0)[:,None,:],g2.shape)
 ca=np.broadcast_to(loc[aa][:,None,:],g1.shape);cb=np.broadcast_to(loc[bb][:,None,:],g2.shape);rv=np.repeat(np.arange(len(aff)*7),3)
 L=coo_matrix((np.r_[g1[la],g2[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,len(nodes))).tocsr()
 r0=(vals-lim).ravel()-np.tile(margin,len(aff));amp=np.asarray(abs(L).sum(1)).ravel()*trust;keep=r0<amp+1e-10;L=L[keep];r0=r0[keep]
 # Material margins have soft slack. Existing linear contact/graph
 # inequalities are hard in the exact alpha subspace.
 nvar=len(nodes);ns=len(r0);S0=-eye(ns,format='csr')
 from scipy.sparse import hstack,vstack,csr_matrix
 C=AA[:,cols].tocsr();mask=np.asarray(abs(C).sum(1)).ravel()>0;C=C[mask];cr=(rh-AA@alpha)[mask];assert cr.min(initial=0)>-1e-7;cr=np.maximum(cr,0.)
 I=eye(nvar,format='csr');Q0=csr_matrix((nvar,ns));Q1=csr_matrix((C.shape[0],ns))
 M=vstack([hstack([L,S0,csr_matrix((L.shape[0],nvar))]),hstack([C,Q1,csr_matrix((C.shape[0],nvar))]),hstack([I,Q0,-I]),hstack([-I,Q0,-I])],format='csr')
 rhs0=np.r_[r0,cr,np.zeros(nvar*2)]
 c=np.r_[-gain[cols]/max(gain.sum(),1e-9)*.015,np.ones(ns),np.full(nvar,.0004)]
 bounds=list(zip(np.maximum(-trust,-alpha[cols]),np.minimum(trust,1-alpha[cols])))+[(0,None)]*ns+[(0,trust)]*nvar
 q=linprog(c,A_ub=M,b_ub=rhs0,bounds=bounds,method='highs-ipm',options={'time_limit':20})
 if not q.success:print('local LP failed',it,q.message,flush=True);trust=max(.01,trust*.6);continue
 delta=q.x[:nvar];acc=None
 for v in [1,.75,.5,.25,.125,.0625]:
  t=alpha.copy();t[cols]+=v*delta
  if np.max(AA@t-rh,initial=0)>1e-7:continue
  k,*_=ev(t);sc=float(gain@t/gain.sum())
  if (k[1]<key[1]-1e-14 or k[0]<key[0])and k[0]<=key[0]*1.2+3:
   if acc is None or (k[1],k[0],-sc)<(acc[0][1],acc[0][0],-acc[1]):acc=(k,sc,t,v)
 if acc is None:
  trust=max(.01,trust*.7);print('no finite step',it,key,flush=True)
 else:
  k,sc,alpha,v=acc;trust=min(.4,trust*1.1);hist.append(dict(iteration=it,key=k,gainFraction=sc,alpha=v,active=len(nodes),affected=len(aff)));print(hist[-1],flush=True)
  if (k[0],k[1])<(bestKey[0],bestKey[1]):best=alpha.copy();bestKey=k
 if time.time()-ts>480:break
U=field(best);assert np.array_equal(U[fixed],Ybase[fixed]);bestA=float(gain@best/gain.sum());tag2='mid-contact-alpha-nonlinear2130-'+str(len(proposals));p0=D/(tag2+'.npz');meta={k:b[k]for k in b.files};meta['field']=U;np.savez_compressed(p0,**meta);q=dict(scope=__doc__,base=base,guide=guide,cutSources=proposals,newParentWitnesses=len(parents),childWitnesses=len(allchild),cuts=cutRows,boneObjective=rows,activeNodes=len(active),constraints=len(rhs),history=hist,initialGainFraction=gain0,bestGainFraction=bestA,bestMaterial=bestKey,maxCutViolation=float(np.max(AA@best-rh,initial=0)),fieldSHA=H(U.tobytes()),fileSHA=H(p0.read_bytes()),releaseReady=False);(G/(tag2+'.json')).write_text(json.dumps(q,indent=2));print(tag2,'DONE',bestA,bestKey,'seconds',time.time()-ts,flush=True)
