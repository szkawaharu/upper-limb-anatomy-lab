"""Lower trapezius local H8 exact-raw scapula depth correction with reciprocal constraints. True
raw/virtual owner support fixed. Protect all actual displayed neighbors
at three measured rigs and conservative bone/source reserve samples.
Exact material, actual contact and full surface audits remain separate."""
from pathlib import Path
import numpy as np,json,gzip,sys,itertools,hashlib,time,subprocess,importlib.util,re,vtk,os
from scipy.sparse import coo_matrix,vstack,hstack,eye,csr_matrix
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0200');R=Path('/tmp/stock-midpoint0030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
base=os.environ.get('QA_BASE','middle-high-a135-h4-1830-nestedguard-localbone1830-dense2');tag=os.environ.get('QA_TAG','middle-trap-separated0100');P=D/(base+'-part');z=np.load(D/(base+'.npz'));Y=z['field'];n=z['n'];h=float(z['step']);T=z['referenceRotation'];N=len(Y);owners=z['pinTrunk'];coord=np.indices(tuple(n)).reshape(3,-1).T
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('base,_,_=evaluate(Y)')])
trust=float(sys.argv[1])if len(sys.argv)>1 else .15;radius=int(sys.argv[2])if len(sys.argv)>2 else 1
guideMeta=json.load(open(os.environ.get('QA_GUIDE','../grid0100/trap-upper-depth-guide0100.json')));assert guideMeta['candidate']==base;hi=z['lo']+h*(n-1);grows=[x for x in guideMeta['rows'] if np.all(np.array(x['source'])>=z['lo']) and np.all(np.array(x['source'])<=hi)];assert grows
GX=np.array([r['source']for r in grows]);target=np.array([r['safeDelta']for r in grows]);guideWeight=np.array([r['weight']for r in grows]);guideWeight/=guideWeight.mean();gj,gw=weights(GX,z['lo'],n,h)
sup=np.unique(gj[gw>1e-12]);near=np.zeros(N,bool)
for i in sup:near|=(abs(coord-coord[i]).max(1)<=radius)
active=np.setdiff1d(np.flatnonzero(near),owners);loc=np.full(N,-1,int);loc[active]=np.arange(len(active));nv=3*len(active);print('guide',len(grows),'active',len(active),'trust',trust,flush=True)
ia,ib=tetra_edges(n);mark=loc>=0;aff=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));A=J(Y,ia[aff],ib[aff],h);vals,GJ=scalar(A,True);aa=loc[ia[aff]];bb=loc[ib[aff]]
g=GJ.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9)
la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff)*7),9)
M0=coo_matrix((np.r_[g[la],-g[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,nv)).tocsr();rh0=(vals-lim).ravel();assert rh0.min(initial=0)>-1e-9
rh0=np.maximum(rh0,0);rh0-=np.minimum(.00005,rh0*.4);amp=np.asarray(abs(M0).sum(1)).ravel()*trust;keep=rh0<amp+1e-9;M0=M0[keep];rh0=rh0[keep]
q=json.load(open(P/'receipt.json'));assert q['ownerFloat32Exact'] and q['edgeViolations']==q['areaViolations']==0
def rd(p,t,k,dim=3):
 b=p.read_bytes();assert H(b)==k;return np.frombuffer(b,t).reshape(-1,dim)
X=rd(P/'lower-source-mm.bin','<f8',q['sourceMmSHA']);F=rd(P/'lower-faces.bin','<u4',q['facesSHA']);pa=rd(P/'lower-parents.bin','<u4',q['parentSHA'],1).ravel();Y0=rd(P/'lower-decoded.bin','<f8',q['decodedSHA'])/S;inside=((X>=z['lo']-1e-9)&(X<=hi+1e-9)).all(1);j,w=weights(np.clip(X,z['lo'],hi),z['lo'],n,h);moved=inside&((loc[j]>=0)&(w>1e-12)).any(1);assert np.max(abs(np.einsum('ij,ijk->ik',w[moved],Y[j[moved]])-Y0[moved]))<1e-8
affected=np.flatnonzero(moved[F].any(1));assert inside[F[affected]].all();pts=np.unique(F[affected]);print('middle affected',len(affected),len(pts),flush=True)
fd=G/(tag+'-affected.u32');F[affected].tofile(fd);vp=P/'lower-decoded.bin'
rows=[];cols=[];vv=[];rhs=[];stats=[];boneChecks=[];meshData=[]
def cut(nodes,ww,ax,bound,force=False):
 v=loc[nodes];m=v>=0
 if not m.any():assert not force or bound>=-1e-10;return
 i=len(rhs);ix=(3*v[m,None]+np.arange(3)).ravel();coef=(ww[m,None]*ax[None,:]).ravel();good=np.abs(coef)>1e-15
 if not good.any():assert not force or bound>=-1e-10;return
 rows.extend([i]*int(good.sum()));cols.extend(ix[good].tolist());vv.extend(coef[good].tolist());rhs.append(float(bound if force else max(0,bound)))
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")])
ns=json.load(open(G/'lower-actual-neighbors0200.json'));audit=G/(base+'-actual-audit');assert audit.exists()
forceTargets={(a['key'],a['parentA'],a['parentB'])for a in guideMeta.get('targets',[])};forced=set();forcedChild=0;forceRows={};margin=float(os.environ.get('QA_FORCE_MARGIN','.001'))
affectedBounds=(Y0[pts].min(0)-trust*1.01,Y0[pts].max(0)+trust*1.01)
for r in ns['neighbors']:
 key=r['id'];f=r['files'];A=rd(Path(f['positions']['path']),f['positions']['dtype'],f['positions']['hash']).astype(float)/S;AF=rd(Path(f['faces']['path']),'<u4',f['faces']['hash']);PB=rd(Path(f['parents']['path']),'<u4',f['parents']['hash'],1).ravel()
 if np.any(A.min(0)>affectedBounds[1])or np.any(A.max(0)<affectedBounds[0]):continue
 old={(q['parentA'],q['parentB'])for q in json.load(gzip.open(audit/(key+'-ledger.json.gz')))['witnesses']};out=G/(tag+'-'+key+'-near.u32');path=f['positions']['path'];path=('f64:'+path)if f['positions']['dtype']=='<f8'else path
 b=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(vp),str(fd),path,f['faces']['path'],str(out),str((trust+1e-8)*S)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);assert len(pairs)==b['exactCandidates'];out.unlink();start=len(rhs);skipped=ambiguous=protected=0
 for x,cc in pairs:
  i=int(affected[x]);cc=int(cc);tgt=(key,int(pa[i]),int(PB[cc]));wanted=tgt in forceTargets
  if (int(pa[i]),int(PB[cc]))in old and not wanted:skipped+=1;continue
  ids=F[i];U=A[AF[cc]];gap,ax=sat(Y0[ids],U)
  if gap<=1e-9:
   if wanted:
    bound=float((U@ax).min()-margin)
    for v in ids:
     oldlen=len(rhs);cut(j[v],w[v],ax,bound-float(Y0[v]@ax),True)
     if len(rhs)>oldlen:forceRows[oldlen]=tgt
    forced.add(tgt);forcedChild+=1
   else:ambiguous+=1
   continue
  bound=float((U@ax).min()-min(.2*gap,max(.05*gap,1e-8)))
  for v in ids:cut(j[v],w[v],ax,bound-float(Y0[v]@ax))
  protected+=1
 rec=dict(neighbor=key,muscle=r['muscle'],near=len(pairs),priorParent=skipped,ambiguous=ambiguous,protected=protected,cuts=len(rhs)-start);stats.append(rec);print(rec,flush=True)
assert forced==forceTargets,(forced,forceTargets)
# independent bone and displayed upper-mesh depth bounds for all affected
# source/posed vertices and centroids, at all unique measured bone rigs
E0=np.unique(np.sort(F[affected][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Xc=np.vstack([X[pts],X[F[affected]].mean(1),X[E0].mean(1)]);jc,wc=weights(np.clip(Xc,z['lo'],hi),z['lo'],n,h);Yc=np.einsum('ij,ijk->ik',wc,Y[jc]);boneLocal=[]
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def depthCuts(label,V,Fb,rot,bp,br,sel,reserve,d0,f,bc,fl,ds,fls,threshold,slackMargin):
 Q=rot.inv().apply(Yc[sel]-bp)+br;rad=np.sqrt(3)*trust+1e-6;limit=np.minimum(d0,-reserve-slackMargin);slack=d0-limit;rel=Q-np.einsum('ij,ijk->ik',bc,V[Fb[f]]);nr=np.linalg.norm(rel,axis=1);normal=rot.apply(rel/np.maximum(nr[:,None],1e-30)*np.sign(d0)[:,None]);bad=((fls!=0)&(np.abs(ds)>1e-6))|((fl!=0)&(np.abs(d0)>1e-6));uu=np.flatnonzero(slack<rad+1e-8);start=len(rhs)
 for p in uu:
  i=sel[p]
  if bad[p]or nr[p]<1e-10:
   for a in np.eye(3):cut(jc[i],wc[i],a,0);cut(jc[i],wc[i],-a,0)
  else:cut(jc[i],wc[i],-normal[p],slack[p])
 rec=dict(bone=label,points=len(sel),nearThreshold=len(uu),adverseBase=int((np.maximum(-d0,0)-reserve>threshold).sum()),uncertain=int(bad.sum()),cuts=len(rhs)-start);boneChecks.append(rec);print('depth',rec,flush=True);boneLocal.append((label,V,Fb,rot,bp,br,sel,reserve,d0,threshold))
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={a['id']:a for a in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({a['id']:a['file']for a in mm});assert len(bones)==82
sr=json.load(open(R/'receipt.json'));rigs=[a['meta']['bones']for a in sr['poses']if a['angle']==135]
for bone,fn in bones.items():
 path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==idmap[path.stem]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(path));r.Update();o=r.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
 seen=set()
 for rig,angle in zip(rigs,[a['angle']for a in sr['poses']if a['angle']==135]):
  rr=rig.get(bone);sig=json.dumps(rr,sort_keys=True)
  if sig in seen:continue
  seen.add(sig);rot=Rotation.from_quat(rr['q'])if rr else Rotation.identity();bp=np.array(rr['p'])/S if rr else np.zeros(3);br=np.array(rr['rest'])/S if rr else np.zeros(3);Q=rot.inv().apply(Yc-bp)+br;rad=np.sqrt(3)*trust+1e-6;sel=np.flatnonzero(((Q>=V.min(0)-rad)&(Q<=V.max(0)+rad)).all(1))
  if not len(sel):continue
  with nd.Mesh(V,Fb)as M:ds,_,_,fls,_=M.query(Xc[sel],threads=3);d0,f,bc,fl,_=M.query(Q[sel],threads=3)
  depthCuts(f'{bone}@{angle}',V,Fb,rot,bp,br,sel,np.maximum(-ds,0),d0,f,bc,fl,ds,fls,.1,.085)
# Forward depths only for exact source-conforming, closed neighbor fields.
for r in ns['neighbors']:
 if r['muscle'] not in ['v59TrapUpper','v59TrapMiddle','v60DeltMid','v60DeltPost']:continue
 f=r['files'];V=rd(Path(f['positions']['path']),'<f8',f['positions']['hash'])/S;Fb=rd(Path(f['faces']['path']),'<u4',f['faces']['hash']);V0=rd(Path(f['source']['path']),'<f8',f['source']['hash']);F0=rd(Path(f['source-faces']['path']),'<u4',f['source-faces']['hash'])
 if r['sourceUnits']=='atlas':V0=np.c_[-(V0[:,0]+14),1.7/S+V0[:,2]-1341,V0[:,1]+72+.08/S]
 elif r['sourceUnits']=='world':V0/=S
 else:assert r['sourceUnits']=='mm'
 rad=np.sqrt(3)*trust+1e-6;sel=np.flatnonzero(((Yc>=V.min(0)-rad)&(Yc<=V.max(0)+rad)).all(1))
 if len(sel):
  with nd.Mesh(V0,F0)as M:ds,_,_,fls,_=M.query(Xc[sel],threads=3)
  with nd.Mesh(V,Fb)as M:d0,f,bc,fl,_=M.query(Yc[sel],threads=3)
  depthCuts(r['muscle'],V,Fb,Rotation.identity(),np.zeros(3),np.zeros(3),sel,np.maximum(-ds,0),d0,f,bc,fl,ds,fls,.005,.001)
meshData.append(('v59TrapLower',Xc,jc,wc,Yc,boneLocal))
exec(compile(Path('research/20270101-0200/lower-reciprocal-guard0200.py').read_text(),'reciprocal-guard','exec'))
# Smooth field change across grid edges.
E=np.unique(np.sort(np.c_[ia.ravel(),ib.ravel()],axis=1),axis=0);E=E[(abs(coord[E[:,0]]-coord[E[:,1]]).sum(1)==1)&mark[E].any(1)]
for p,q in E:
 for ax in np.eye(3):
  cut(np.array([p,q]),np.array([1.,-1.]),ax,trust*.65);cut(np.array([p,q]),np.array([-1.,1.]),ax,trust*.65)
M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();rhs=np.asarray(rhs);keep=rhs<np.asarray(abs(M1).sum(1)).ravel()*trust+1e-10;M1=M1[keep];rhs=rhs[keep]
del vv,rows,cols
print('LP after bounded redundant row prune',M1.shape,M1.nnz,flush=True)
obj=np.zeros((N,3))
for i in range(len(gj)):
 t=target[i]/max(np.linalg.norm(target[i]),1e-12)*guideWeight[i];np.add.at(obj,gj[i],gw[i,:,None]*t)
v=obj[active].ravel();v/=max(abs(v).max(initial=0),1e-12);I=eye(nv,format='csr')
sphereHistory=[]
for iteration in range(int(os.environ.get('QA_BALL_ITER','8'))+1):
 A0=vstack([M0,M1],format='csr');b0=np.r_[rh0,rhs];O=csr_matrix((A0.shape[0],nv));mat=vstack([hstack([A0,O]),hstack([I,-I]),hstack([-I,-I])],format='csr')
 ans=linprog(np.r_[-v,np.full(nv,.003)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':90,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
 if not ans.success:
  sphereHistory.append(dict(iteration=iteration,solver=str(ans.message)));break
 dd=np.zeros_like(Y);dd[active]=ans.x[:nv].reshape(-1,3);rv,norm,viol=rBallViolation(dd);sel=np.flatnonzero(sph&(viol>1e-7))
 rec0=dict(iteration=iteration,solver=str(ans.message),objective=float(-ans.fun),ballViolation=len(sel),maxBallViolationMm=float(viol[sph].max(initial=0)),maxShiftMm=float(np.linalg.norm(dd,axis=1).max()),rows=A0.shape[0]);sphereHistory.append(rec0);print('RECIPROCAL ball',rec0,flush=True)
 if len(sel)==0:break
 if iteration==int(os.environ.get('QA_BALL_ITER','8')):break
 C,b=rSupportMatrix(rv,norm,sel);M1=vstack([M1,C],format='csr');rhs=np.r_[rhs,b]
receipt=dict(scope=__doc__,base=base,trust=trust,radius=radius,active=len(active),ownerNodes=len(owners),guidePoints=len(grows),constraints=A0.shape[0],contact=stats,depth=boneChecks,forcedGroups=sorted(forced),forcedChildren=forcedChild,solver=str(ans.message),reciprocal=recStats,sphereHistory=sphereHistory,releaseReady=False)
# Reuse independently exercised exact material correction and sample feedback;
# threshold is per depth reserve (bone .1 mm, upper split .005 mm).
s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();s=s[s.index('if ans.success:'):]
s=s.replace("boneLocal in meshData:","boneLocal in meshData:").replace("for bone,V,Fb,rot,bp,br,sel,reserve,d0 in boneLocal:","for bone,V,Fb,rot,bp,br,sel,reserve,d0,threshold in boneLocal:")
s=s.replace('np.maximum(b,.1)','np.maximum(b,threshold)').replace("(b>.1)","(b>threshold)").replace("(c>.1)","(c>threshold)").replace("-reserve[v]-.1","-reserve[v]-threshold")
s=s.replace("kw['locallyReleasedPosteriorNodes']=np.union1d(z['locallyReleasedPosteriorNodes'],np.intersect1d(post,active));","")
if forced:s=s.replace("for t in [.75,1,.5,.25]:","for t in [1.]:")
s=s.replace("  return checks,feedback","  rc,rf=reciprocalSamples(U);checks.append(rc);feedback.extend(rf);return checks,feedback")
s=s.replace("for it in range(4):","for it in range(8):")

exec(compile(s,'upper-material-polish','exec'))
