"""Direct local 3D guide displacement with conservative near-contact
and source-relative numerical bone-depth constraints included from outset.
Exact material, original owner, full source-parent contact and all-bone
tests are independent postconditions; no clinical or release claims."""
from pathlib import Path
import numpy as np,json,gzip,sys,itertools,hashlib,time,subprocess,importlib.util,re,vtk
from scipy.sparse import coo_matrix,vstack,hstack,eye,csr_matrix
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid2230');R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
base='mid-contact-alpha-polish2130-5';P=D/(base+'-parts');z=np.load(D/(base+'.npz'));Y=z['field'];n=z['n'];h=float(z['step']);T=z['referenceRotation'];N=len(Y);owners=np.union1d(z['pinScapula'],z['pinHumerus']);post=z['posteriorFrozenNodes'];coord=np.indices(tuple(n)).reshape(3,-1).T
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('base,_,_=evaluate(Y)')])
mode=sys.argv[1] if len(sys.argv)>1 else 'mid';assert mode in ['mid','post'];tag='direct-guarded-guide2230-'+mode;trust=float(sys.argv[2]) if len(sys.argv)>2 else .25;radius=int(sys.argv[3]) if len(sys.argv)>3 else 2
grows=[q for q in json.load(open('../grid2200/ray-safe-guide10mm2200.json'))['rows']if q['safeAlpha']>.1 and q['muscle']==('v60DeltMid' if mode=='mid' else 'v60DeltPost')]
GX=np.array([r['source']for r in grows]);target=np.array([r['safeDelta']for r in grows]);gj,gw=weights(GX,z['lo'],n,h);supports=np.unique(gj[gw>1e-12]);near=np.zeros(N,bool)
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
 for st in sr['source']:
  l=st['id']
  if l in ['v60DeltMid','v60DeltPost']:continue
  lp=R/pose['files'][l]['name'];lf=R/'reference'/st['files']['faces']['name'];V=read(R,pose['files'][l],'<f4').astype(float)/S;FA=read(R/'reference',st['files']['faces'],'<u4')
  od=G/(tag+'-'+k+'--'+l+'-near.u32');q=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(vp),str(fd),str(lp),str(lf),str(od),str((trust+1e-8)*S)],text=True));pairs=np.fromfile(od,'<u4').reshape(-1,2);assert len(pairs)==q['exactCandidates'];od.unlink()
  if not len(pairs):continue
  prev=json.load(gzip.open(P/f'{k}--{l}-ledger.json.gz'));old={(q['parentA'],q['parentB'])for q in prev['witnesses']};before=len(rhs);skipped=0;ambiguous=0;protected=0
  for x,c in pairs:
   i=int(affected[x]);c=int(c)
   if (int(pa[i]),c) in old:skipped+=1;continue
   ids=F[i];B0=V[FA[c]];gap,ax=sat(m0[ids],B0)
   if gap<=1e-9:
    # Could be source-existing contact; do not use numerically ambiguous
    # axis as evidence of separation. Retain for exact independent check.
    ambiguous+=1;continue
   # Bound all moving vertices on same side of fixed triangle.
   bound=float((B0@ax).min()-min(.2*gap,max(.05*gap,1e-8)))
   for v in ids:cut(j[v],w[v],ax,bound-float(m0[v]@ax))
   protected+=1
  stats.append(dict(A=k,B=l,near=len(pairs),priorChildParent=skipped,ambiguous=ambiguous,protected=protected,cuts=len(rhs)-before))
  print('contact',stats[-1],flush=True)
 # Sample every affected child vertex and every affected centroid. The exact
 # conforming mesh bounds after optimization are required for whole-surface gate.
 Xc=np.vstack([X[pts],X[F[affected]].mean(1)]);jc,wc=weights(Xc,z['lo'],n,h);Yc=np.einsum('ij,ijk->ik',wc,Y[jc]);boneLocal=[]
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
  rec=dict(muscle=k,bone=bone,points=len(sel),nearThreshold=len(u),adverseBase=int((np.maximum(-d0,0)-reserve>.1).sum()),uncertain=int(bad.sum()),cuts=len(rhs)-start);boneChecks.append(rec);print('bone',rec,flush=True);boneLocal.append((bone,V,Fb,rot,bp,br,sel,reserve,d0))
 meshData.append((k,Xc,jc,wc,Yc,boneLocal))
# Smooth local displacement and avoid arbitrary outer spikes: coordinate edge difference bound.
E=np.unique(np.sort(np.c_[ia.ravel(),ib.ravel()],axis=1),axis=0);E=E[(np.abs(coord[E[:,0]]-coord[E[:,1]]).sum(1)==1)&(mark[E].any(1))]
for p,q in E:
 for axis in np.eye(3):
  cut(np.array([p,q]),np.array([1.,-1.]),axis,trust*.55);cut(np.array([p,q]),np.array([-1.,1.]),axis,trust*.55)
M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();A0=vstack([M0,M1],format='csr');b0=np.r_[rh0,rhs];print('LP',A0.shape, A0.nnz,flush=True)
# Directional objective in exactly the same source guide frame; L1 regularizer.
obj=np.zeros((N,3))
for i in range(len(gj)):
 t=target[i]/max(np.linalg.norm(target[i]),1e-12)
 np.add.at(obj,gj[i],gw[i,:,None]*t)
v=obj[active].ravel();v/=max(np.abs(v).max(initial=0),1e-12)
I=eye(nv,format='csr');O=csr_matrix((A0.shape[0],nv));mat=vstack([hstack([A0,O]),hstack([I,-I]),hstack([-I,-I])],format='csr')
ans=linprog(np.r_[-v,np.full(nv,.001)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':75})
receipt=dict(scope=__doc__,base=base,mode=mode,active=len(active),realOwnerNodes=len(owners),trust=trust,radius=radius,guidePoints=len(grows),constraints=A0.shape[0],contact=stats,bone=boneChecks,solver=str(ans.message),releaseReady=False)
if ans.success:
 delta=np.zeros_like(Y);delta[active]=ans.x[:nv].reshape(-1,3);assert np.allclose(delta[owners],0)
 j0=J(Y,ia,ib,h);jd=J(delta,ia,ib,h);trials=[];best=None
 for t in [1,.75,.5,.25,.125]:
  U=Y+t*delta;met0=met(j0+t*jd);ev=np.linalg.eigvalsh((T.T@(j0+t*jd)+(T.T@(j0+t*jd)).transpose(0,2,1))*.5)[:,0];q=dict(scale=t,bad=met0['badTets'],monoBad=int((ev<.005).sum()),maxDeltaMm=float(np.linalg.norm(t*delta,axis=1).max()),guideProgress=float(np.sum(np.einsum('ij,ijk->ik',gw,(t*delta)[gj])*target)/np.sum(target*target)));trials.append(q);print('material',q,flush=True)
  if q['bad'] or q['monoBad'] or q['guideProgress']<=0:continue
  checks=[];valid=True
  for k,Xc,jc,wc,Yc,boneLocal in meshData:
   Y1=np.einsum('ij,ijk->ik',wc,U[jc])
   for bone,V,Fb,rot,bp,br,sel,reserve,d0 in boneLocal:
    Q1=rot.inv().apply(Y1[sel]-bp)+br
    with nd.Mesh(V,Fb)as M:d1,_,_,fl,_=M.query(Q1,threads=3)
    b=np.maximum(-d0,0)-reserve;c=np.maximum(-d1,0)-reserve;bad=(c>np.maximum(b,.1)+1e-6)|((fl!=0)&(np.abs(d1)>1e-6));checks.append(dict(muscle=k,bone=bone,points=len(sel),adverseBase=int((b>.1).sum()),adverseNow=int((c>.1).sum()),worsened=int(bad.sum()),maxExtra=float(c.max(initial=0))))
    if bad.any():valid=False
  q['sampleChecks']=checks;q['samplePass']=valid;print('sample guard',[(r['muscle'],r['bone'],r['worsened'])for r in checks],flush=True)
  if valid:best=(U,q);break
 receipt['trials']=trials
 if best:
  U,q=best;assert np.array_equal(U[owners],Y[owners]);kw={k:z[k]for k in z.files};kw['field']=U;kw['locallyReleasedPosteriorNodes']=np.union1d(z['locallyReleasedPosteriorNodes'],np.intersect1d(post,active));f=D/(tag+'.npz');np.savez_compressed(f,**kw);receipt.update(candidate=q,fileSHA=H(f.read_bytes()))
receipt['seconds']=time.time()-ts
(G/(tag+'.json')).write_text(json.dumps(receipt,indent=2));print('DONE',receipt.get('candidate'),receipt['seconds'],flush=True)
