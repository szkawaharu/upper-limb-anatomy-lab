"""Paired closed source mid/post deltoid map. One independent proximal H3
candidate toward the existing scapular rigid frame of the 161 source-linked
screen witnesses, not a new attachment or bone-coverage constraint.
Preserve exact boundary, material and sampled reciprocal depth. Exact encoded
triangle and native full-body display remain separate acceptance tests."""
from pathlib import Path
import numpy as np,json,hashlib,re,sys,importlib.util,itertools,vtk,gzip,time,subprocess,os
from fractions import Fraction as Fr
from scipy.sparse import coo_matrix,csr_matrix,vstack,hstack,eye
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
G=Path('../grid1100'); R=Path('/tmp/stock-midpoint0030'); B=Path('../grid1030/prior-payload');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
base='posterior-proximal-h3-base1030';tag=sys.argv[1];trust=float(sys.argv[2]);P=G/(base+'-parts');z=np.load(G/(base+'.npz'));Y=z['field'];lo=z['lo'];n=z['n'];h=float(z['step']);hi=lo+h*(n-1);T=z['referenceRotation'];N=len(Y);active=z['free'];loc=np.full(N,-1,int);loc[active]=np.arange(len(active));mark=loc>=0;nv=3*len(active)
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('def evaluate(Y)')])
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
r=json.load(open(P/'receipt.json'));assert r['allShapeAndOwnersPassed'] and r['changedFromCoarseVertices']==0
def rd(p,t,sha):
 b=Path(p).read_bytes();assert H(b)==sha;return np.frombuffer(b,t).reshape(-1,3)
surfs={}
for q in r['rows']:
 k=q['id'];X=rd(P/f'{k}-source-mm.bin','<f8',q['sourceMmSHA']);V=rd(P/f'{k}-decoded.bin','<f8',q['decodedSHA'])/S;F=rd(P/f'{k}-faces.bin','<u4',q['facesSHA']);inside=((X>=lo-1e-9)&(X<=hi+1e-9)).all(1);j,w=weights(np.clip(X,lo,hi),lo,n,h);moved=inside&(mark[j]&(w>1e-12)).any(1);ii=np.flatnonzero(moved[F].any(1));assert inside[F[ii]].all();v=np.unique(F[ii]);E=np.unique(np.sort(F[ii][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
 Xc=np.vstack([X[v],X[E].mean(1),X[F[ii]].mean(1)]);Yc=np.vstack([V[v],V[E].mean(1),V[F[ii]].mean(1)]);jc,wc=weights(np.clip(Xc,lo,hi),lo,n,h);assert np.max(abs(np.einsum('ij,ijk->ik',wc,Y[jc])-Yc),initial=0)<1e-7;surfs[k]=dict(X=X,V=V,F=F,j=j,w=w,inside=inside,moved=moved,affected=ii,Xc=Xc,Yc=Yc,jc=jc,wc=wc)
 print(k,'affected',len(ii),'sample',len(Xc),flush=True)
# Source-frame objective; endpoint diagnostic only.
guides=json.load(gzip.open('research/20270101-1030/posterior-raw-source-targets1030.json.gz'));Xg=np.array([x['rawSourceMm']for x in guides]);Tg=np.array([x['targetSourceScapulaFrameMm']for x in guides]);jg,wg=weights(Xg,lo,n,h);Yg=np.einsum('ij,ijk->ik',wg,Y[jg]);dv=Tg-Yg;Lguide=np.linalg.norm(dv,axis=1);obj=np.zeros_like(Y)
for j0,w0,v0,l in zip(jg,wg,dv,Lguide):np.add.at(obj,j0,w0[:,None]*v0[None,:]/max(l,1e-9)*min(l,5))
v=obj[active].ravel();v/=max(abs(v).max(),1e-12)
# Material tangent constraints (seven exact invariants audited after solve).
ia,ib=tetra_edges(n);aff=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));vals,GJ=scalar(J(Y,ia[aff],ib[aff],h),True);aa=loc[ia[aff]];bb=loc[ib[aff]]
g=GJ.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff)*7),9)
M0=coo_matrix((np.r_[g[la],-g[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,nv)).tocsr();rh0=(vals-lim).ravel();assert rh0.min(initial=0)>-1e-8;rh0=np.maximum(rh0,0);rh0-=np.minimum(.00005,rh0*.4);keep=rh0<np.asarray(abs(M0).sum(1)).ravel()*trust+1e-9;M0=M0[keep];rh0=rh0[keep]
rows=[];cols=[];vv=[];rhs=[]
def cut(nodes,ww,ax,bound):
 ids=loc[nodes];m=ids>=0
 if not m.any():return
 ix=(3*ids[m,None]+np.arange(3)).ravel();c=(ww[m,None]*ax[None,:]).ravel();good=np.abs(c)>1e-14
 if not good.any():return
 rows.extend([len(rhs)]*int(good.sum()));cols.extend(ix[good].tolist());vv.extend(c[good].tolist());rhs.append(float(max(0,bound)))
coord=np.indices(tuple(n)).reshape(3,-1).T
for i in active:
 for axis in range(3):
  for sign in [-1,1]:
   c=coord[i].copy();c[axis]+=sign
   if np.any(c<0)or np.any(c>=n):continue
   k=np.ravel_multi_index(c,tuple(n))
   if mark[k] and k<i:continue
   for a in np.eye(3):cut(np.array([i,k]),np.array([1.,-1.]),a,trust*.45);cut(np.array([i,k]),np.array([-1.,1.]),a,trust*.45)
rad=np.sqrt(3)*trust+1e-7;checks=[];fw=[];recip=[];nearStats=[];feedback=os.environ.get("QA_SAT_FEEDBACK")
if feedback:
 s0=Path("research/20261231-2330/direct-close-smooth2330.py").read_text();exec(s0[s0.index("def sat("):s0.index("for k in ['v60DeltMid','v60DeltPost']")])
sr=json.load(open(R/'receipt.json'));assert sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones']
# Stock neighbors and independently verified actual upper and middle candidates.
neigh=[]
mid=surfs['v60DeltMid'];assert not mid['moved'].any();neigh.append(('rawMid',mid['V'],mid['F'],Rotation.identity(),np.zeros(3),np.zeros(3),True,False))
for q in sr['source']:
 k=q['id']
 if k in surfs:continue
 p=pose['files'][k];f=q['files']['faces'];A=rd(R/p['name'],'<f4',p['sha']).astype(float)/S;F=rd(R/'reference'/f['name'],'<u4',f['sha'])
 neigh.append((k,A,F,Rotation.identity(),np.zeros(3),np.zeros(3),False,False))
bm=json.load(open(B/'manifest.json'));assert bm['rig']['135']==rig
for k,mode in [('v59TrapUpper','lip100135'),('v59TrapMiddle','middle-clear135')]:
 q=next(x for x in bm['rows']if x['mode']==mode);A=(rd(B/q['hi'],'<f4',q['highSHA']).astype(float)+rd(B/q['lo'],'<f4',q['lowSHA']).astype(float))/S;F=rd(B/q['f'],'<u4',q['facesSHA']);neigh.append((k+'-candidate',A,F,Rotation.identity(),np.zeros(3),np.zeros(3),True,False))
ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
for name,fn in bones.items():
 f=Path('/tmp/atlas0530')/fn;assert H(f.read_bytes())==ix[f.stem]['sha256'];reader=vtk.vtkSTLReader();reader.SetFileName(str(f));reader.Update();o=reader.GetOutput();a=vtk_to_numpy(o.GetPoints().GetData()).astype(float);A=np.c_[-(a[:,0]+14),1.7/S+a[:,2]-1341,a[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o);q=rig.get(name);rot=Rotation.from_quat(q['q'])if q else Rotation.identity();bp=np.asarray(q['p'])/S if q else np.zeros(3);br=np.asarray(q['rest'])/S if q else np.zeros(3);neigh.append((name,A,F,rot,bp,br,True,True))
for k,s in surfs.items():
 X,V,F,j,w,moved,Xc,Yc,jc,wc=[s[x]for x in ['X','V','F','j','w','moved','Xc','Yc','jc','wc']]
 if not len(Yc):continue
 bound=[Yc.min(0)-rad,Yc.max(0)+rad]
 with nd.Mesh(V,F)as U,nd.Mesh(X,F)as U0:
  for name,A,AF,rot,bp,br,closed,bone in neigh:
   Ap=rot.apply(A-br)+bp
   if name=='rawMid' and k=='v60DeltMid':continue
   if np.any(Ap.min(0)>bound[1])or np.any(Ap.max(0)<bound[0]):continue
   if feedback and (bone or closed or name.startswith('v59') or name=='v58Subscap'):
    p0=G/(tag+'-'+name+'-near-pos.f64');f0=G/(tag+'-'+name+'-near-faces.u32');f1=G/(tag+'-affected.u32');out=G/(tag+'-'+name+'-near-pairs.u32')
    (Ap*S).astype('<f8').tofile(p0);AF.astype('<u4').tofile(f0);F[s['affected']].astype('<u4').tofile(f1)
    resp=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(P/f'{k}-decoded.bin'),str(f1),'f64:'+str(p0),str(f0),str(out),str(rad*S)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==resp['exactCandidates'];out.unlink();p0.unlink();f0.unlink();f1.unlink()
    # Protect every baseline separated pair via a fixed separating plane at
    # the same immutable geometry. Numerical ambiguous near-zero gaps freeze
    # the local vertex support unless exact classification confirms contact.
    sd=Path('research/pec_three_exact_contact1230.py').read_text();exactns={'Q':Fr,'Fraction':Fr,'np':np};exec(compile(sd[sd.index('def add('):sd.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),exactns)
    cl=exactns['classifyQ'];start=len(rhs);prot=existing=amb=0;seen=set()
    for aa0,bb0 in pairs:
     i=int(s['affected'][aa0]);bb0=int(bb0);ids=F[i];other=Ap[AF[bb0]];gap,axis=sat(V[ids],other)
     if gap<=1e-9:
      # Large negative robust overlap, or exact contact, needs depth rather
      # than separation; otherwise freeze uncertain separated support.
      if gap< -1e-8:existing+=1;continue
      A0=[tuple(Fr.from_float(float(x))for x in p)for p in V[ids]];B0=[tuple(Fr.from_float(float(x))for x in p)for p in other]
      typ,_=cl(A0,B0)
      if typ!='separated':existing+=1;continue
      for ix in ids:
       for ax in np.eye(3):cut(j[ix],w[ix],ax,0);cut(j[ix],w[ix],-ax,0)
      amb+=1;seen.add((i,bb0));continue
     target=float((other@axis).min()-min(.2*gap,max(.05*gap,1e-8)))
     for ix in ids:cut(j[ix],w[ix],axis,target-float(V[ix]@axis))
     prot+=1;seen.add((i,bb0))
    if name=='scapula':
     known=json.load(open(feedback))['addedChildPairs'];assert all(tuple(x)in seen for x in known),len(set(map(tuple,known))-seen)
    nearStats.append(dict(muscle=k,neighbor=name,near=len(pairs),protected=prot,ambiguousFrozen=amb,baselineContactOrOverlap=existing,cuts=len(rhs)-start));print('SAT',nearStats[-1],flush=True)
   Q=rot.inv().apply(Yc-bp)+br;sel=np.flatnonzero(((Q>=A.min(0)-rad)&(Q<=A.max(0)+rad)).all(1))
   if len(sel) and closed:
    with nd.Mesh(A,AF)as M:
     d0,fi,bc,fl,_=M.query(Q[sel],threads=3)
     if bone:ds,_,_,fls,_=M.query(Xc[sel],threads=3)
     else:ds=np.zeros(len(sel));fls=np.zeros(len(sel),int)
    reserve=np.maximum(-ds,0);threshold=.1 if bone else .005;tol=.085 if bone else .004
    bad=((fl!=0)&(abs(d0)>1e-6))|((fls!=0)&(abs(ds)>1e-6));rel=Q[sel]-np.einsum('ij,ijk->ik',bc,A[AF[fi]]);L=np.linalg.norm(rel,axis=1);gr=rot.apply(rel/np.maximum(L[:,None],1e-30)*np.sign(d0)[:,None]);sl=d0-np.minimum(d0,-reserve-tol);guard=np.flatnonzero((sl<rad)|bad);before=len(rhs)
    for i0 in guard:
     i=sel[i0]
     if bad[i0]or L[i0]<1e-10:
      for ax in np.eye(3):cut(jc[i],wc[i],ax,0);cut(jc[i],wc[i],-ax,0)
     else:cut(jc[i],wc[i],-gr[i0],sl[i0])
    fw.append((k,name,A,AF,rot,bp,br,sel,reserve,d0,bad,threshold));checks.append(dict(muscle=k,neighbor=name,direction='forward',samples=len(sel),constraints=len(rhs)-before,uncertainty=int(bad.sum())))
   # Reciprocal points: bone/neighbor vertices, edges, centroids near affected surface.
   Lf=AF[((Ap[AF].min(1)<=bound[1])&(Ap[AF].max(1)>=bound[0])).all(1)];I=np.unique(Lf);E=np.unique(np.sort(Lf[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);p=np.vstack([Ap[I],Ap[E].mean(1),Ap[Lf].mean(1)]);srcQ=np.vstack([A[I],A[E].mean(1),A[Lf].mean(1)]);keep=((p>=bound[0])&(p<=bound[1])).all(1);p=p[keep];srcQ=srcQ[keep]
   if not len(p):continue
   d0,fi,bc,fl,_=U.query(p,threads=3)
   if bone:ds,_,_,fls,_=U0.query(srcQ,threads=3)
   else:ds=np.zeros(len(p));fls=np.zeros(len(p),int)
   reserve=np.maximum(-ds,0);threshold=.1 if bone else .005;bad=((fl!=0)&(abs(d0)>1e-6))|((fls!=0)&(abs(ds)>1e-6));point=np.einsum('ij,ijk->ik',bc,V[F[fi]]);sp=np.einsum('ij,ijk->ik',bc,X[F[fi]]);jj,ww=weights(np.clip(sp,lo,hi),lo,n,h);keep=moved[F[fi]].any(1)&((d0<rad)|bad);before=len(rhs)
   for i in np.flatnonzero(keep):
    d=p[i]-point[i];Ln=np.linalg.norm(d)
    if bad[i]or Ln<1e-10:
     for ax in np.eye(3):cut(jj[i],ww[i],ax,0);cut(jj[i],ww[i],-ax,0)
    else:
     # signed distance derivative wrt moving closest surface; guard positive gaps too.
     gr=-np.sign(d0[i])*d/Ln;sl=d0[i]-min(d0[i],-reserve[i]-(.085 if bone else .004));cut(jj[i],ww[i],-gr,sl)
   recip.append((k,name,p,reserve,d0,bad,threshold));checks.append(dict(muscle=k,neighbor=name,direction='reciprocal',samples=len(p),constraints=len(rhs)-before,uncertainty=int(bad.sum())));print(checks[-1],flush=True)
M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();rhs=np.asarray(rhs);keep=rhs<np.asarray(abs(M1).sum(1)).ravel()*trust+1e-9;M1=M1[keep];rhs=rhs[keep];I=eye(nv,format='csr');history=[]
for it in range(4):
 A=vstack([M0,M1],format='csr');b=np.r_[rh0,rhs];Z=csr_matrix((A.shape[0],nv));mat=vstack([hstack([A,Z]),hstack([I,-I]),hstack([-I,-I])],format='csr');print('LP',it,mat.shape,mat.nnz,flush=True)
 ans=linprog(np.r_[-v,np.full(nv,.004)],A_ub=mat,b_ub=np.r_[b,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':150,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
 if not ans.success:break
 dd=np.zeros_like(Y);dd[active]=ans.x[:nv].reshape(-1,3);va,GJ=scalar(J(Y+dd,ia[aff],ib[aff],h),True);bad=va<lim+1e-7
 gg=GJ.transpose(0,1,3,2).reshape(-1,9)/h;M=coo_matrix((np.r_[gg[la],-gg[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,nv)).tocsr();rb=(va-lim-1e-7).ravel()+M@dd[active].ravel();choose=bad.ravel()&(rb>=0);history.append(dict(iteration=it,violations=int(bad.sum()),cuts=int(choose.sum())));print(history[-1],flush=True)
 if not choose.any():break
 M1=vstack([M1,M[choose]],format='csr');rhs=np.r_[rhs,rb[choose]]
summary=dict(scope=__doc__,tag=tag,base=base,trust=trust,guideCount=len(guides),checks=checks,nearStats=nearStats,solver=str(ans.message),history=history,trials=[],releaseReady=False)
if ans.success:
 for alpha in [1,.75,.5,.25,.125]:
  U=Y+alpha*dd;bad=int((scalar(J(U,ia,ib,h))<lim).any(1).sum());Ug=np.einsum('ij,ijk->ik',wg,U[jg]);gain=Lguide-np.linalg.norm(Tg-Ug,axis=1);q=dict(alpha=alpha,materialViolations=bad,meanTargetGainMm=float(gain.mean()),medianTargetGainMm=float(np.median(gain)),maxTargetLossMm=float(-gain.min()),depth=[],shape=[])
  if bad or gain.mean()<=1e-5:summary['trials'].append(q);continue
  new={}
  for k,s in surfs.items():
   V=s['V'].copy();i=s['inside'];V[i]=np.einsum('ij,ijk->ik',s['w'][i],U[s['j'][i]]);F=s['F'];X=s['X'];norm=lambda x:np.linalg.norm(x,axis=-1);A=X[F];B0=V[F];er=norm(B0-B0[:,[1,2,0]])/norm(A-A[:,[1,2,0]]);ar=norm(np.cross(B0[:,1]-B0[:,0],B0[:,2]-B0[:,0]))/norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));q['shape'].append(dict(muscle=k,bad=int(((er<.5)|(er>2)).sum()+((ar<.5)|(ar>2)).sum())));new[k]=V
  def test(d1,fl,d0,unc,res,t):
   d0e=np.maximum(-d0,0)-res;d1e=np.maximum(-d1,0)-res;return dict(worse=int((d1e>np.maximum(d0e,t)+1e-6).sum()),uncertainNew=int((((fl!=0)&(abs(d1)>1e-6))&~unc).sum()))
  for k,name,A,F,rot,bp,br,sel,res,d0,unc,t in fw:
   s=surfs[k];P0=np.einsum('ij,ijk->ik',s['wc'][sel],U[s['jc'][sel]])
   with nd.Mesh(A,F)as M:d1,_,_,fl,_=M.query(rot.inv().apply(P0-bp)+br,threads=3)
   q['depth'].append(dict(muscle=k,neighbor=name,direction='forward',**test(d1,fl,d0,unc,res,t)))
  for k in surfs:
   with nd.Mesh(new[k],surfs[k]['F'])as M:
    for kk,name,p,res,d0,unc,t in recip:
     if kk!=k:continue
     d1,_,_,fl,_=M.query(p,threads=3);q['depth'].append(dict(muscle=k,neighbor=name,direction='reciprocal',**test(d1,fl,d0,unc,res,t)))
  q['samplePass']=all(x['worse']==x['uncertainNew']==0 for x in q['depth'])and all(x['bad']==0 for x in q['shape']);summary['trials'].append(q);print('trial',alpha,'gain',gain.mean(),'samplePass',q['samplePass'],'worse',sum(x['worse']for x in q['depth']),'newUncertain',sum(x['uncertainNew']for x in q['depth']),flush=True)
  if q['samplePass']:
   a=dict(z);a['field']=U;np.savez_compressed(G/(tag+'.npz'),**a);meta=json.load(open(G/(base+'.json')));meta.update(tag=tag,base=base,fieldSHA=H(U.tobytes()),alpha=alpha,meanTargetGainMm=q['meanTargetGainMm'],releaseReady=False);(G/(tag+'.json')).write_text(json.dumps(meta,indent=2));break
(G/(tag+'-lp.json')).write_text(json.dumps(summary,indent=2))
