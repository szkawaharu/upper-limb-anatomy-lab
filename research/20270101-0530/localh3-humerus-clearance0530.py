"""Experimental localized H3 bone-clearance direction, exact owner boundary
preserved, bounded material linearization and all-near-bone directional guards.
All candidates require independent exact material and coupled contact checks;
no geometry adoption from LP alone."""
from pathlib import Path
import numpy as np,json,hashlib,re,sys,importlib.util,itertools,vtk,os
from scipy.sparse import coo_matrix,csr_matrix,vstack,hstack,eye
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid0400');R=Path('/tmp/stock-component1000');S=.00555
base='deltoid-humerus-localh3-base-b0400';P=D/(base+'-parts');z=np.load(G/(base+'.npz'));Y=z['field'];n=z['n'];h=float(z['step']);T=z['referenceRotation'];N=len(Y);active=z['free'];trust=float(sys.argv[1]);tag='deltoid-h3-clearance0530-'+str(trust).replace('.','p');H=lambda b:hashlib.sha256(b).hexdigest()
extra=np.empty(0,dtype=int)
if os.environ.get('QA_FEEDBACK'):
 feedback=json.load(open(os.environ['QA_FEEDBACK']));assert feedback['base']==base
 extra=np.asarray(feedback['temporaryLocks'],int);assert np.isin(extra,active).all();active=np.setdiff1d(active,extra)
 tag=os.environ['QA_TAG']

s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('def evaluate(Y)')])
loc=np.full(N,-1,int);loc[active]=np.arange(len(active));nv=3*len(active);ia,ib=tetra_edges(n);mark=loc>=0;aff=np.flatnonzero(mark[ia].any(1)|mark[ib].any(1));A=J(Y,ia[aff],ib[aff],h);vals,GJ=scalar(A,True);aa=loc[ia[aff]];bb=loc[ib[aff]]
g=GJ.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff)*7),9)
M0=coo_matrix((np.r_[g[la],-g[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,nv)).tocsr();rh0=(vals-lim).ravel();assert rh0.min(initial=0)>-1e-9;rh0=np.maximum(rh0,0);rh0-=np.minimum(.0001,rh0*.5);keep=rh0<np.asarray(abs(M0).sum(1)).ravel()*trust+1e-9;M0=M0[keep];rh0=rh0[keep]
rows=[];cols=[];vv=[];rhs=[]
def cut(nodes,ww,ax,bound):
 v=loc[nodes];m=v>=0
 if not m.any():return
 ix=(3*v[m,None]+np.arange(3)).ravel();c=(ww[m,None]*ax[None,:]).ravel();good=np.abs(c)>1e-14
 if not good.any():return
 i=len(rhs);rows.extend([i]*int(good.sum()));cols.extend(ix[good].tolist());vv.extend(c[good].tolist());rhs.append(float(max(0,bound)))
sr=json.load(open(R/'receipt.json'));rig=next(x for x in sr['poses']if x['angle']==135)['meta']['bones'];manifest=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={x['id']:x for x in manifest['verified']};html=Path('index.html').read_text();mb=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mb});assert len(bones)==82
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
lo=z['lo'];hi=lo+3*(n-1);obj=np.zeros((N,3));checks=[];guide=[]
for k in ['v60DeltMid','v60DeltPost']:
 X=np.fromfile(P/f'{k}-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3)
 isInside=((X>=lo-1e-9)&(X<=hi+1e-9)).all(1)
 fids=np.flatnonzero(isInside[F].all(1));E=np.unique(np.sort(F[fids][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);vid=np.unique(F[fids]);Xc=np.vstack([X[vid],X[E].mean(1),X[F[fids]].mean(1)])
 if not len(Xc):continue
 j,w=weights(np.clip(Xc,lo,hi),lo,n,h);m=(mark[j]&(w>1e-12)).any(1);Xc=Xc[m];j=j[m];w=w[m];Yc=np.einsum('ij,ijk->ik',w,Y[j]);rad=np.sqrt(3)*trust+1e-6
 for bone,fn in bones.items():
  f=Path('/tmp/atlas0530')/fn;assert H(f.read_bytes())==idmap[f.stem]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(f));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];Fb=vtk_to_numpy(o.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4')
  rr=rig.get(bone);rot=Rotation.from_quat(rr['q'])if rr else Rotation.identity();bp=np.asarray(rr['p'])/S if rr else np.zeros(3);br=np.asarray(rr['rest'])/S if rr else np.zeros(3);Q=rot.inv().apply(Yc-bp)+br
  sel=np.flatnonzero(((Q>=V.min(0)-rad)&(Q<=V.max(0)+rad)).all(1))
  if not len(sel):continue
  with nd.Mesh(V,Fb)as bm:
   ds,_,_,fl,_=bm.query(Xc[sel],threads=4);d0,fi,bc,fl0,_=bm.query(Q[sel],threads=4)
  reserve=np.maximum(-ds,0);ex=np.maximum(-d0,0)-reserve;rel=Q[sel]-np.einsum('ij,ijk->ik',bc,V[Fb[fi]]);norm=np.linalg.norm(rel,axis=1);grad=rot.apply(rel/np.maximum(norm[:,None],1e-30)*np.sign(d0)[:,None]);bad=((fl!=0)&(abs(ds)>1e-6))|((fl0!=0)&(abs(d0)>1e-6));slack=d0-np.minimum(d0,-reserve-.085)
  guard=np.flatnonzero((slack<rad)|bad)
  for t in guard:
   i=sel[t]
   if bad[t] or norm[t]<1e-10:
    for ax in np.eye(3):cut(j[i],w[i],ax,0);cut(j[i],w[i],-ax,0)
   else:cut(j[i],w[i],-grad[t],slack[t])
  if k=='v60DeltMid' and bone=='humerus':
   ix=np.flatnonzero((ex>.1)&~bad&(norm>1e-10))
   order=ix[np.argsort(ex[ix])[-min(len(ix),3000):]]
   for t in order:
    i=sel[t];factor=(ex[t]-.1)**2;np.add.at(obj,j[i],w[i,:,None]*grad[t]*factor)
   guide=[dict(samplePoints=len(sel),adverse=int(len(ix)),maxExtraMm=float(ex.max(initial=0)),guidePoints=len(order))]
  checks.append(dict(muscle=k,bone=bone,points=len(sel),guard=len(guard),adverse=int((ex>.1).sum()),maxExtraMm=float(ex.max(initial=0)),uncertain=int(bad.sum())))
  print(checks[-1],flush=True)
assert guide and guide[0]['guidePoints']>0
# Smooth neighboring grid node displacements.
coord=np.indices(tuple(n)).reshape(3,-1).T
for p in active:
 for axis in range(3):
  for sign in [-1,1]:
   c=coord[p].copy();c[axis]+=sign
   if np.any(c<0)or np.any(c>=n):continue
   q=np.ravel_multi_index(c,tuple(n))
   if mark[q] and q<p:continue
   for u in np.eye(3):cut(np.array([p,q]),np.array([1.,-1.]),u,trust*.45);cut(np.array([p,q]),np.array([-1.,1.]),u,trust*.45)
M1=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();rhs=np.asarray(rhs);ke=rhs<np.asarray(abs(M1).sum(1)).ravel()*trust+1e-10;M1=M1[ke];rhs=rhs[ke]
v=obj[active].ravel();v/=max(np.abs(v).max(initial=0),1e-12);A0=vstack([M0,M1],format='csr');b0=np.r_[rh0,rhs];I=eye(nv,format='csr');Z=csr_matrix((A0.shape[0],nv));mat=vstack([hstack([A0,Z]),hstack([I,-I]),hstack([-I,-I])],format='csr')
ans=linprog(np.r_[-v,np.full(nv,.007)],A_ub=mat,b_ub=np.r_[b0,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':90,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
assert ans.success,ans.message
delta=np.zeros_like(Y);delta[active]=ans.x[:nv].reshape(-1,3);assert np.max(abs(delta[z['fixed']]))==0
for alpha in [1.,.5,.25,.125]:
 new=Y+alpha*delta;val=scalar(J(new,ia,ib,h));viol=int((val<lim-1e-12).any(1).sum())
 print('ALPHA',alpha,'material violations',viol,'max change',np.linalg.norm(new-Y,axis=1).max(),flush=True)
 if not viol:
  a=dict(z);a['field']=new;a['base']=Y;a['fixed']=np.union1d(z['fixed'],extra);a['free']=active;np.savez_compressed(G/(tag+'.npz'),**a)
  q=dict(json.load(open(G/(base+'.json'))));q.update(tag=tag,scope=__doc__,base=base,temporaryFeedbackLocks=extra.tolist(),trust=trust,alpha=alpha,guide=guide,checks=checks,constraintRows=int(A0.shape[0]),objective=float(-ans.fun),maxDeltaMm=float(np.linalg.norm(new-Y,axis=1).max()),fieldSHA=H(new.tobytes()),releaseReady=False);(G/(tag+'.json')).write_text(json.dumps(q,indent=2));print('CANDIDATE',tag,flush=True);break
else:raise RuntimeError('all trial scales violated existing material bounds')
