"""Source-relative shoulder gap local shared deltoid guide displacement with conservative near-contact
and source-relative numerical bone-depth constraints included from outset.
Exact material, original owner, full source-parent contact and all-bone
tests are independent postconditions; no clinical or release claims."""
from pathlib import Path
import numpy as np,json,gzip,sys,itertools,hashlib,time,subprocess,importlib.util,re,vtk,os
from scipy.sparse import coo_matrix,vstack,hstack,eye,csr_matrix
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0400');R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
base=os.environ.get('QA_BASE','mid-contact-alpha-polish2130-5');P=D/(base+'-parts');z=np.load(D/(base+'.npz'));Y=z['field'];n=z['n'];h=float(z['step']);T=z['referenceRotation'];N=len(Y);owners=np.union1d(z['pinScapula'],z['pinHumerus']);post=z['posteriorFrozenNodes'];owners=np.union1d(owners,np.setdiff1d(post,z['locallyReleasedPosteriorNodes']));coord=np.indices(tuple(n)).reshape(3,-1).T
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('base,_,_=evaluate(Y)')])
mode=sys.argv[1] if len(sys.argv)>1 else 'mid';assert mode in ['mid','post','both'];tag=os.environ.get('QA_TAG','direct-close-smooth2330-'+mode+('-wide' if len(sys.argv)>4 else ''));trust=float(sys.argv[2]) if len(sys.argv)>2 else .25;radius=int(sys.argv[3]) if len(sys.argv)>3 else 2
guidePath=os.environ.get('QA_GUIDE','../grid2200/ray-safe-guide10mm2200.json');guideMeta=json.load(open(guidePath));grows=[q for q in guideMeta['rows']if q['safeAlpha']>.1 and q['bone']==os.environ.get('QA_FOCUS_BONE','humerus') and (mode=='both' or q['muscle']==('v60DeltMid' if mode=='mid' else 'v60DeltPost'))]
GX=np.array([r['source']for r in grows]);target=np.array([r['safeDelta']for r in grows]);gj,gw=weights(GX,z['lo'],n,h)
# Use the remaining source-ray soft guide vector rather than repeatedly
# requesting the original displacement. Weight nearby, potentially closable
# visible shoulder-bone rays more strongly; not a visibility mandate.
ori=np.load(D/(guideMeta.get('candidate','mid-contact-alpha-polish2130-5')+'.npz'));assert all(np.array_equal(z[k],ori[k])for k in ['lo','n','step','pinScapula','pinHumerus'])
deltaPrev=np.einsum('ij,ijk->ik',gw,(Y-ori['field'])[gj]);target=target-deltaPrev
rayDistance=np.array([r['poseDistanceMm']for r in grows]);guideWeight=np.array([r['weight']for r in grows]);guideWeight/=guideWeight.mean()
print('source-relative shoulder clearance guide, not forced bone coverage',len(grows),flush=True)
supports=np.unique(gj[gw>1e-12]);near=np.zeros(N,bool)
for i in supports:near|=(np.abs(coord-coord[i]).max(1)<=radius)
active=np.setdiff1d(np.flatnonzero(near),owners);loc=np.full(N,-1,int);loc[active]=np.arange(len(active));nv=3*len(active);print('mode',mode,'guide',len(GX),'active',len(active),'trust',trust,flush=True)
ia,ib=tetra_edges(n);mark=loc>=0;aff=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));A=J(Y,ia[aff],ib[aff],h);vals,GJ=scalar(A,True);aa=loc[ia[aff]];bb=loc[ib[aff]]
g=GJ.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9)
la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff)*7),9)
M0=coo_matrix((np.r_[g[la],-g[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,nv)).tocsr();rh0=(vals-lim).ravel();assert rh0.min(initial=0)>-1e-9
rh0=np.maximum(rh0,0);rh0-=np.minimum(.0001,rh0*.5);amp=np.asarray(abs(M0).sum(1)).ravel()*trust;keep=rh0<amp+1e-9;M0=M0[keep];rh0=rh0[keep]
# Conservative guard superset for all stock muscles near every affected child face.
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={a['id']:a for a in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({a['id']:a['file']for a in mm});assert len(bones)==82
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
def read(path,q,typ):
 raw=(path/q['name']).read_bytes();assert H(raw)==q['sha'];return np.frombuffer(raw,typ).reshape(-1,3)
rows=[];cols=[];vv=[];rhs=[];stats=[];boneChecks=[];meshData=[]
def cut(nodes,ww,ax,bound):
 v=loc[nodes];m=v>=0
 if not m.any():return
 i=len(rhs);ix=(3*v[m,None]+np.arange(3)).ravel();coef=(ww[m,None]*ax[None,:]).ravel();good=np.abs(coef)>1e-15
 if not good.any():return
 rows.extend([i]*int(good.sum()));cols.extend(ix[good].tolist());vv.extend(coef[good].tolist());rhs.append(float(max(0,bound)))
def sat(T0,U):
 ea=T0[[1,2,0]]-T0;eb=U[[1,2,0]]-U;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.r_[na[None,:],nb[None,:],np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)];ln=np.linalg.norm(ax,axis=1);ax=ax[ln>1e-12]/ln[ln>1e-12,None];A=T0@ax.T;B=U@ax.T;g1=B.min(0)-A.max(0);g2=A.min(0)-B.max(0);k=int(np.argmax(np.r_[g1,g2]));sgn=1 if k<len(ax)else-1;return float(g1[k]if sgn==1 else g2[k-len(ax)]),ax[k%len(ax)]*sgn
for k in ['v60DeltMid','v60DeltPost']:
 X=np.fromfile(P/f'{k}-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(P/f'{k}-parents.bin','<u4');m0=np.fromfile(P/f'{k}-decoded.bin','<f8').reshape(-1,3)/S;j,w=weights(X,z['lo'],n,h);moved=((loc[j]>=0)&(w>1e-12)).any(1);assert np.max(np.abs(np.einsum('ij,ijk->ik',w,Y[j])-m0))<2e-9
 affected=np.flatnonzero(moved[F].any(1));pts=np.unique(F[affected]);print(k,'affected child faces',len(affected),'vertices',len(pts),flush=True)
 if not len(affected):continue
 fd=G/(tag+'-'+k+'-affected.u32');F[affected].tofile(fd);vp=P/f'{k}-decoded.bin'
 # For every potentially new contact, use a separating axis at baseline.
 # Already contacting original/source-defined pairs are not labelled newly clear.
 for st in json.load(open(G/'deltoid-humerus-neighbors0400.json'))['neighbors']:
  l=st['muscle']
  if l in ['v60DeltMid','v60DeltPost']:continue
  f0=st['files'];lp=Path(f0['positions']['path']);lf=Path(f0['faces']['path'])
  def rread(k,dim=3):
   r=f0[k];b=Path(r['path']).read_bytes();assert H(b)==r['hash'];return np.frombuffer(b,r['dtype']).reshape(-1,dim)
  V=rread('positions').astype(float)/S;FA=rread('faces');PB=rread('parents',1).ravel()
  if (V.min(0)>m0[pts].max(0)+trust).any()or(V.max(0)<m0[pts].min(0)-trust).any():continue
  od=G/(tag+'-'+k+'--'+l+'-near.u32');path=('f64:'+str(lp))if f0['positions']['dtype']=='<f8'else str(lp);q=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(vp),str(fd),path,str(lf),str(od),str((trust+1e-8)*S)],text=True));pairs=np.fromfile(od,'<u4').reshape(-1,2);assert len(pairs)==q['exactCandidates'];od.unlink()
  if not len(pairs):continue
  prev=json.load(gzip.open(G/('deltoid-humerus-base-'+k+'0400-actual-audit')/(st['id']+'-ledger.json.gz')));old={(q['parentA'],q['parentB'])for q in prev['witnesses']};before=len(rhs);skipped=ambiguous=protected=0
  for x,c in pairs:
   i=int(affected[x]);c=int(c)
   if (int(pa[i]),int(PB[c]))in old:skipped+=1;continue
   ids=F[i];B0=V[FA[c]];gap,ax=sat(m0[ids],B0)
   if gap<=1e-9:ambiguous+=1;continue
   bound=float((B0@ax).min()-min(.2*gap,max(.05*gap,1e-8)))
   for v in ids:cut(j[v],w[v],ax,bound-float(m0[v]@ax))
   protected+=1
  stats.append(dict(A=k,B=l,near=len(pairs),priorChildParent=skipped,ambiguous=ambiguous,protected=protected,cuts=len(rhs)-before));print('contact',stats[-1],flush=True)
 # Sample every affected child vertex and every affected centroid. The exact
 # conforming mesh bounds after optimization are required for whole-surface gate.
 E0=np.unique(np.sort(F[affected][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Xc=np.vstack([X[pts],X[F[affected]].mean(1),X[E0].mean(1)]);jc,wc=weights(Xc,z['lo'],n,h);Yc=np.einsum('ij,ijk->ik',wc,Y[jc]);boneLocal=[]
 for bone,fn in bones.items():
  path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==idmap[path.stem]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(path));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
  r=rig.get(bone);rot=Rotation.from_quat(r['q'])if r else Rotation.identity();bp=np.asarray(r['p'])/S if r else np.zeros(3);br=np.asarray(r['rest'])/S if r else np.zeros(3);Q=rot.inv().apply(Yc-bp)+br;rad=np.sqrt(3)*trust+1e-6;lo=V.min(0)-rad;hi=V.max(0)+rad;sel=np.flatnonzero(((Q>=lo)&(Q<=hi)).all(1))
  if not len(sel):continue
  # Source signed depth reserve and actual baseline gradient.
  with nd.Mesh(V,Fb)as M:
   ds,_,_,fl,_=M.query(Xc[sel],threads=3);d0,f,bc,fl0,_=M.query(Q[sel],threads=3)
  reserve=np.maximum(-ds,0);limit=np.minimum(d0,-reserve-.085);slack=d0-limit;rel=Q[sel]-np.einsum('ij,ijk->ik',bc,V[Fb[f]]);nr=np.linalg.norm(rel,axis=1);norm=rot.apply(rel/np.maximum(nr[:,None],1e-30)*np.sign(d0)[:,None]);bad=(fl!=0)&(np.abs(ds)>1e-6)|(fl0!=0)&(np.abs(d0)>1e-6);u=np.flatnonzero(slack<rad+1e-8);start=len(rhs)
  for p in u:
   i=sel[p]
   if bad[p] or nr[p]<1e-10:
    for axis in np.eye(3):cut(jc[i],wc[i],axis,0);cut(jc[i],wc[i],-axis,0)
   else:cut(jc[i],wc[i],-norm[p],slack[p])
  rec=dict(muscle=k,bone=bone,points=len(sel),nearThreshold=len(u),adverseBase=int((np.maximum(-d0,0)-reserve>.1).sum()),uncertain=int(bad.sum()),cuts=len(rhs)-start);boneChecks.append(rec);print('bone',rec,flush=True);boneLocal.append((bone,V,Fb,rot,bp,br,sel,reserve,d0,.1))
 # Forward signed-depth guard to each fixed displayed muscle in local support.
 for st in json.load(open(G/'deltoid-humerus-neighbors0400.json'))['neighbors']:
  l=st['muscle']
  if l not in ['v59TrapUpper','v59TrapMiddle','v59TrapLower']:continue
  f0=st['files'];read2=lambda key:np.frombuffer(Path(f0[key]['path']).read_bytes(),f0[key]['dtype']).reshape(-1,3)
  V=read2('positions').astype(float)/S;Fb=read2('faces');V0=read2('source').astype(float);F0=read2('source-faces')
  if st['sourceUnits']=='atlas':V0=np.c_[-(V0[:,0]+14),1.7/S+V0[:,2]-1341,V0[:,1]+72+.08/S]
  elif st['sourceUnits']=='world':V0/=S
  else:assert st['sourceUnits']=='mm'
  rad=np.sqrt(3)*trust+1e-6;sel=np.flatnonzero(((Yc>=V.min(0)-rad)&(Yc<=V.max(0)+rad)).all(1))
  if not len(sel):continue
  with nd.Mesh(V0,F0)as M:ds,_,_,fl,_=M.query(Xc[sel],threads=3)
  with nd.Mesh(V,Fb)as M:d0,f,bc,fl0,_=M.query(Yc[sel],threads=3)
  reserve=np.zeros_like(ds);limit=np.minimum(d0,-.004);slack=d0-limit;rel=Yc[sel]-np.einsum('ij,ijk->ik',bc,V[Fb[f]]);nr=np.linalg.norm(rel,axis=1);norm=rel/np.maximum(nr[:,None],1e-30)*np.sign(d0)[:,None];bad=(fl!=0)&(np.abs(ds)>1e-6)|(fl0!=0)&(np.abs(d0)>1e-6);uu=np.flatnonzero(slack<rad+1e-8);start=len(rhs)
  for t in uu:
   i=sel[t]
   if bad[t]or nr[t]<1e-10:
    for axis in np.eye(3):cut(jc[i],wc[i],axis,0);cut(jc[i],wc[i],-axis,0)
   else:cut(jc[i],wc[i],-norm[t],slack[t])
  rec=dict(muscle=k,bone=l,points=len(sel),nearThreshold=len(uu),adverseBase=int((np.maximum(-d0,0)-reserve>.005).sum()),uncertain=int(bad.sum()),cuts=len(rhs)-start);boneChecks.append(rec);print('muscle depth',rec,flush=True)
  boneLocal.append((l,V,Fb,Rotation.identity(),np.zeros(3),np.zeros(3),sel,reserve,d0,.005))
 meshData.append((k,Xc,jc,wc,Yc,boneLocal))
exec(compile(Path('research/20270101-0400/deltoid-coupled-reciprocal-guard0400.py').read_text(),'deltoid-reciprocal-guards','exec'))
# Optional nonworsening linear constraints on the visibly diagnosed
# parent-internal chart seams. Original source edges are not included.
# Certified material and actual nonlinear seam evaluation still required.
creaseGuard=[]
cf=os.environ.get('QA_CREASE_WITNESSES')
if cf:
 def normg(X):
  u=X[1]-X[0];v=X[2]-X[0];nn=np.cross(u,v);ln=np.linalg.norm(nn);assert ln>1e-12;return u,v,nn/ln,ln
 def grad_cos(t,other):
  u,v,nn,ln=normg(t);cos=nn@other;g=(other-cos*nn)/ln;gb=np.cross(v,g);gc=np.cross(g,u);return np.array([-gb-gc,gb,gc])
 source=json.load(gzip.open(cf))
 for k in ['v60DeltMid','v60DeltPost']:
  X=np.fromfile(P/f'{k}-source-mm.bin','<f8').reshape(-1,3);V=np.fromfile(P/f'{k}-decoded.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);j,w=weights(X,z['lo'],n,h)
  selected=[r for r in source if r['tag']==base and r['muscle']==k and r.get('excessDeg',r['dihedralDeg'])>20]
  guarded=0;worst=0
  for r in selected:
   f0,f1=r['adjacentFaces'];i0,i1=F[f0],F[f1];T0,T1=V[i0],V[i1];n0=normg(T0)[2];n1=normg(T1)[2];cos=float(np.clip(n0@n1,-1,1));angle=np.rad2deg(np.arccos(cos));assert abs(angle-r['dihedralDeg'])<1e-6
   verts=np.r_[i0,i1];grad=np.r_[grad_cos(T0,n1),grad_cos(T1,n0)]
   nodes=j[verts].ravel();value=(w[verts,:,None]*grad[:,None,:]).reshape(-1,3);uni=np.unique(nodes);agg=np.zeros((len(uni),3));np.add.at(agg,np.searchsorted(uni,nodes),value);mask=loc[uni]>=0
   if not mask.any():continue
   v=uni[mask];a=agg[mask];g=-a.ravel();cc=(3*loc[v,None]+np.arange(3)).ravel();good=np.abs(g)>1e-14
   if not good.any():continue
   srcAngle=float(r.get('sourceDihedralDeg',0.));excess=angle-srcAngle;upper=min(179.99,srcAngle+max(30.,excess));bound=max(0.,cos-np.cos(np.deg2rad(upper)))
   q=len(rhs);rows.extend([q]*int(good.sum()));cols.extend(cc[good].tolist());vv.extend(g[good].tolist());rhs.append(bound);guarded+=1;worst=max(worst,float(excess))
   if srcAngle>8 and angle>=srcAngle:
    # Do not flatten natural source ridges: constrain the linearized source-angle floor.
    floor=max(0.,srcAngle-5.);bound0=max(0.,np.cos(np.deg2rad(floor))-cos);q=len(rhs);rows.extend([q]*int(good.sum()));cols.extend(cc[good].tolist());vv.extend((-g[good]).tolist());rhs.append(bound0)
  creaseGuard.append(dict(muscle=k,visibleSeams=len(selected),guarded=guarded,maxDeg=worst))
 print('crease guards',creaseGuard,flush=True)
# Smooth local displacement and avoid arbitrary outer spikes: coordinate edge difference bound.
E=np.unique(np.sort(np.c_[ia.ravel(),ib.ravel()],axis=1),axis=0);E=E[(np.abs(coord[E[:,0]]-coord[E[:,1]]).sum(1)==1)&(mark[E].any(1))]
for p,q in E:
 for axis in np.eye(3):
  cut(np.array([p,q]),np.array([1.,-1.]),axis,trust*.55);cut(np.array([p,q]),np.array([-1.,1.]),axis,trust*.55)
M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();rhs=np.asarray(rhs);keep=rhs<np.asarray(abs(M1).sum(1)).ravel()*trust+1e-10;M1=M1[keep];rhs=rhs[keep]
del vv,rows,cols
# Directional objective in exactly the same source guide frame; L1 regularizer.
obj=np.zeros((N,3))
for i in range(len(gj)):
 t=target[i]/max(np.linalg.norm(target[i]),1e-12)*guideWeight[i]
 np.add.at(obj,gj[i],gw[i,:,None]*t)
v=obj[active].ravel();v/=max(np.abs(v).max(initial=0),1e-12)
I=eye(nv,format='csr');sphereHistory=[]
for it in range(9):
 A0=vstack([M0,M1],format='csr');b0=np.r_[rh0,rhs];O=csr_matrix((A0.shape[0],nv));mat=vstack([hstack([A0,O]),hstack([I,-I]),hstack([-I,-I])],format='csr')
 ans=linprog(np.r_[-v,np.full(nv,.003)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':90,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
 if not ans.success:break
 dd=np.zeros_like(Y);dd[active]=ans.x[:nv].reshape(-1,3);C,B,stats0=ball_cuts(dd);stats0.update(iteration=it,objective=float(-ans.fun),rows=A0.shape[0]);sphereHistory.append(stats0);print('RECIPROCAL BALL',stats0,flush=True)
 if not stats0['total'] or it==8:break
 M1=vstack([M1,C],format='csr');rhs=np.r_[rhs,B]
receipt=dict(scope=__doc__,base=base,mode=mode,active=len(active),ownerAndExistingComputationalFixedNodes=len(owners),trust=trust,radius=radius,guidePoints=len(grows),guideFocus=os.environ.get('QA_FOCUS_BONE','humerus'),rayDistanceMm=[float(rayDistance.min()),float(np.median(rayDistance)),float(rayDistance.max())],constraints=A0.shape[0],contact=stats,bone=boneChecks,creaseGuards=creaseGuard,solver=str(ans.message),reciprocal=[r['meta']for r in reciprocal],sphereHistory=sphereHistory,releaseReady=False)
if ans.success:
 delta=np.zeros_like(Y);delta[active]=ans.x[:nv].reshape(-1,3);assert np.array_equal(delta[owners],np.zeros_like(delta[owners]))
 def materialq(U):
  B=J(U,ia,ib,h);val=scalar(B);err=np.maximum(lim-val,0)
  return (int((err>0).any(1).sum()),float(np.sum(err*err)),float(err.max(initial=0))),val,err
 def polish(t):
  U=Y+t*delta;log=[];key,*_=materialq(U);trust0=.05
  for it in range(12):
   key,val,err=materialq(U);bad=np.flatnonzero((err>0).any(1))
   if not len(bad):return U,log,key
   near=np.unique(np.r_[ia[bad].ravel(),ib[bad].ravel()]);mk=np.zeros(N,bool);mk[near]=True
   if it%3==2 or len(bad)<=5:
    ri=np.flatnonzero(mk[ia].any(1)|mk[ib].any(1));near=np.unique(np.r_[ia[ri].ravel(),ib[ri].ravel()])
   local=np.intersect1d(near,active);ll=np.full(N,-1,int);ll[local]=np.arange(len(local));mk=ll>=0;aff0=np.flatnonzero(mk[ia].any(1)|mk[ib].any(1));m=len(local)*3
   if not m:break
   val,GJ=scalar(J(U,ia[aff0],ib[aff0],h),True);aa=ll[ia[aff0]];bb=ll[ib[aff0]];g=GJ.transpose(0,1,3,2).reshape(-1,9)/h
   ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff0)*7),9)
   L=coo_matrix((np.r_[g[la],-g[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff0)*7,m)).tocsr()
   rhs0=(val-lim).ravel();rhs0-=np.where(rhs0<0,.0001,np.minimum(np.maximum(rhs0,0)*.2,.0001))
   amp=np.asarray(abs(L).sum(1)).ravel()*trust0;keep=rhs0<amp+1e-10;L=L[keep];rhs0=rhs0[keep]
   cols0=(3*loc[local,None]+np.arange(3)).ravel();C=M1[:,cols0].tocsr();cm=np.asarray(abs(C).sum(1)).ravel()>0;C=C[cm];cur=(U-Y)[active].ravel();rr=np.asarray(rhs)-M1@cur;assert rr.min(initial=0)>-1e-6;cr=np.maximum(rr[cm],0)
   # Only material violations are soft; contact, bone, smoothing and displacement limits stay hard.
   ns=len(rhs0);Q=-eye(ns,format='csr');I=eye(m,format='csr');O=csr_matrix((m,ns))
   M=vstack([hstack([L,Q,csr_matrix((ns,m))]),hstack([C,csr_matrix((C.shape[0],ns)),csr_matrix((C.shape[0],m))]),hstack([I,O,-I]),hstack([-I,O,-I])],format='csr')
   bl=np.maximum(-trust0,-trust-cur[cols0]);bu=np.minimum(trust0,trust-cur[cols0])
   a1=linprog(np.r_[-.0002*v[cols0],np.ones(ns),np.full(m,.0001)],A_ub=M,b_ub=np.r_[rhs0,cr,np.zeros(2*m)],bounds=list(zip(bl,bu))+[(0,None)]*ns+[(0,trust0)]*m,method='highs-ipm',options={'time_limit':20})
   if not a1.success:trust0*=.6;log.append(dict(it=it,solver=str(a1.message)));continue
   d=a1.x[:m].reshape(-1,3);accepted=None
   for scale in [1,.75,.5,.25,.125,.0625]:
    V=U.copy();V[local]+=scale*d;q,*_=materialq(V);outside=float(np.max(M1@(V-Y)[active].ravel()-rhs,initial=0))
    if outside>1e-7:continue
    if q[1]<key[1]-1e-15 and q[0]<=key[0]*1.2+3:
     if accepted is None or (q[1],q[0])<(accepted[0][1],accepted[0][0]):accepted=(q,V,scale)
   if accepted is None:trust0*=.6;log.append(dict(it=it,key=key,noStep=True));continue
   key,U,scale=accepted;log.append(dict(it=it,key=key,active=len(local),scale=scale));print('direct polish',t,log[-1],flush=True);trust0=min(.12,trust0*1.15)
  key,*_=materialq(U);return U,log,key
 def samples(U):
  checks=[];feedback=[]
  for k,Xc,jc,wc,Yc,boneLocal in meshData:
   Y1=np.einsum('ij,ijk->ik',wc,U[jc])
   for bone,V,Fb,rot,bp,br,sel,reserve,d0,threshold in boneLocal:
    Q1=rot.inv().apply(Y1[sel]-bp)+br
    with nd.Mesh(V,Fb)as M:d1,f,bc,fl,_=M.query(Q1,threads=3)
    b=np.maximum(-d0,0)-reserve;c=np.maximum(-d1,0)-reserve;uncertain=(fl!=0)&(np.abs(d1)>1e-6);unchanged=np.all(Y1[sel]==Yc[sel],axis=1);preserved=uncertain&unchanged&(d1==d0);bad=(c>np.maximum(b,threshold)+1e-6)|(uncertain&~preserved);ids=np.flatnonzero(bad)
    checks.append(dict(muscle=k,bone=bone,points=len(sel),adverseBase=int((b>threshold).sum()),adverseNow=int((c>threshold).sum()),worsened=len(ids),preservedUnchangedUncertain=int(preserved.sum()),stillUnresolvedForRelease=int(uncertain.sum()),maxExtra=float(c.max(initial=0)),maxWorsening=float((c-np.maximum(b,threshold)).max(initial=0)),witnesses=[dict(sourceMm=Xc[sel[v]].tolist(),baselineExtra=float(b[v]),currentExtra=float(c[v]))for v in ids[:30]]))
    for v in ids[:40]:
     i=sel[v];vec=Q1[v]-bc[v]@V[Fb[f[v]]];nr=np.linalg.norm(vec)
     if nr<1e-10 or (fl[v]!=0 and abs(d1[v])>1e-6):continue
     axis=rot.apply(vec/nr*np.sign(d1[v]));desired=min(d0[v],-reserve[v]-threshold)
     feedback.append(dict(nodes=jc[i],weights=wc[i],axis=axis,bound=float(d1[v]-desired-.0001)))
  rc,rf=reciprocal_samples(U);checks.extend(rc);feedback.extend(rf);return checks,feedback
 def local_bone_feedback(U,fb):
  if not fb:return None
  nodes=np.unique(np.concatenate([r['nodes']for r in fb]));mark0=np.zeros(N,bool);mark0[nodes]=True
  ring=np.flatnonzero(mark0[ia].any(1)|mark0[ib].any(1));nodes=np.intersect1d(np.unique(np.r_[ia[ring].ravel(),ib[ring].ravel()]),active)
  if not len(nodes):return None
  ll=np.full(N,-1,int);ll[nodes]=np.arange(len(nodes));mark0=ll>=0;aff0=np.flatnonzero(mark0[ia].any(1)|mark0[ib].any(1));m=len(nodes)*3
  val,GJ=scalar(J(U,ia[aff0],ib[aff0],h),True);aa=ll[ia[aff0]];bb=ll[ib[aff0]];g=GJ.transpose(0,1,3,2).reshape(-1,9)/h
  ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff0)*7),9)
  L=coo_matrix((np.r_[g[la],-g[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff0)*7,m)).tocsr()
  b=(val-lim).ravel();b=np.maximum(b,0);b-=np.minimum(b*.2,.00005);tr=.025;keep=b<(np.asarray(abs(L).sum(1)).ravel()*tr+1e-10);L=L[keep];b=b[keep]
  cols0=(3*loc[nodes,None]+np.arange(3)).ravel();C=M1[:,cols0].tocsr();cm=np.asarray(abs(C).sum(1)).ravel()>0;C=C[cm];cur=(U-Y)[active].ravel();rr=np.asarray(rhs)-M1@cur;assert rr.min(initial=0)>-1e-6;cr=np.maximum(rr[cm],0)
  ar=[];ac=[];av=[];ab=[]
  for i,r in enumerate(fb):
   ab.append(r['bound'])
   for q,w in zip(r['nodes'],r['weights']):
    if ll[q]<0:continue
    ar.extend([i]*3);ac.extend((3*ll[q]+np.arange(3)).tolist());av.extend((-w*r['axis']).tolist())
  Q=coo_matrix((av,(ar,ac)),shape=(len(ab),m)).tocsr();A=vstack([L,C,Q],format='csr');I=eye(m,format='csr');M=vstack([hstack([A,csr_matrix((A.shape[0],m))]),hstack([I,-I]),hstack([-I,-I])],format='csr')
  bl=np.maximum(-tr,-trust-cur[cols0]);bu=np.minimum(tr,trust-cur[cols0])
  q=linprog(np.r_[np.zeros(m),np.ones(m)],A_ub=M,b_ub=np.r_[b,cr,ab,np.zeros(2*m)],bounds=list(zip(bl,bu))+[(0,tr)]*m,method='highs',options={'time_limit':20})
  if not q.success:print('feedback infeasible',q.message,flush=True);return None
  V=U.copy();V[nodes]+=q.x[:m].reshape(-1,3);key,*_=materialq(V)
  if key[0] or np.max(M1@(V-Y)[active].ravel()-rhs,initial=0)>1e-7:print('feedback nonlinear material or hard linear failure',key,flush=True);return None
  return V
 trials=[];best=None
 for t in [.75,1,.5,.25]:
  U,history,key=polish(t);disp=U-Y;q=dict(scale=t,materialUnionBad=key[0],materialSeverity=key[1],materialWorst=key[2],polish=history,maxDeltaMm=float(np.linalg.norm(disp,axis=1).max()),guideProgress=float(np.sum(guideWeight*np.einsum('ij,ij->i',np.einsum('ij,ijk->ik',gw,disp[gj]),target))/np.sum(guideWeight*np.einsum('ij,ij->i',target,target))),unweightedProgress=float(np.sum(np.einsum('ij,ijk->ik',gw,disp[gj])*target)/np.sum(target*target)),maxLinearGuardViolation=float(np.max(M1@disp[active].ravel()-rhs,initial=0)));trials.append(q);print('material',q,flush=True)
  if key[0] or q['guideProgress']<=0 or q['maxLinearGuardViolation']>1e-7:continue
  checks,fb=samples(U);q['feedbackHistory']=[]
  for it in range(8):
   total=sum(x['worsened']for x in checks);print('actual sample guard',[(r['muscle'],r['bone'],r['worsened'],r['maxWorsening'])for r in checks],flush=True)
   if total==0:break
   if not fb or total>40:break
   V=local_bone_feedback(U,fb)
   q['feedbackHistory'].append(dict(iteration=it,previousWorsened=total,witnesses=[r['witnesses']for r in checks if r['worsened']],finite=V is not None))
   if V is None:break
   U=V;checks,fb=samples(U)
  valid=not any(r['worsened']for r in checks);q['sampleChecks']=checks;q['samplePass']=valid;disp=U-Y;q.update(maxDeltaMm=float(np.linalg.norm(disp,axis=1).max()),guideProgress=float(np.sum(guideWeight*np.einsum('ij,ij->i',np.einsum('ij,ijk->ik',gw,disp[gj]),target))/np.sum(guideWeight*np.einsum('ij,ij->i',target,target))),unweightedProgress=float(np.sum(np.einsum('ij,ijk->ik',gw,disp[gj])*target)/np.sum(target*target)),maxLinearGuardViolation=float(np.max(M1@disp[active].ravel()-rhs,initial=0)))
  if valid:best=(U,q);break
 receipt['trials']=trials
 if best:
  U,q=best;assert np.array_equal(U[owners],Y[owners]);kw={k:z[k]for k in z.files};kw['field']=U;kw['locallyReleasedPosteriorNodes']=np.union1d(z['locallyReleasedPosteriorNodes'],np.intersect1d(post,active));f=D/(tag+'.npz');np.savez_compressed(f,**kw);receipt.update(candidate=q,fileSHA=H(f.read_bytes()))
receipt['seconds']=time.time()-ts
(G/(tag+'.json')).write_text(json.dumps(receipt,indent=2));print('DONE',receipt.get('candidate'),receipt['seconds'],flush=True)
