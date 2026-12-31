"""Research-only attempt to remove existing middle/anterior source-
separated contact pairs with local geometry, while keeping entire
checked posterior field fixed at input and all true owners unchanged.
No change to anterior proxy, no forced anatomical reassignment.
Exact independent checks after each geometric proposal, no release."""
from pathlib import Path
import numpy as np,json,gzip,sys,itertools,time,hashlib,importlib.util,vtk
from scipy.sparse import coo_matrix,hstack,vstack,eye,csr_matrix
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid2130');R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();tag=sys.argv[1];A=D/(tag+'-parts');z=np.load(D/(tag+'.npz'));Y=z['field'].copy();N=len(Y);n=z['n'];h=float(z['step']);T=z['referenceRotation'];owners=np.union1d(z['pinScapula'],z['pinHumerus']);fixed=np.union1d(owners,z['posteriorFrozenNodes']);fixedRef=Y[fixed].copy();coord=np.indices(tuple(n)).reshape(3,-1).T
src=Path('research/20261231-1000/component-grid1000.py').read_text();exec(src[src.index('def weights('):src.index('def locks(')]);exec(src[src.index('def tetra_edges('):src.index('def metrics(')]);ia,ib=tetra_edges(n)
src=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(src[src.index('def scalar('):src.index('base,_,_=evaluate(Y)')])
X=np.fromfile(A/'v60DeltMid-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(A/'v60DeltMid-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(A/'v60DeltMid-parents.bin','<u4');j,w=weights(X,z['lo'],n,h);P0=np.fromfile(A/'v60DeltMid-decoded.bin','<f8').reshape(-1,3)/S;pos=lambda U:np.einsum('ij,ijk->ik',w,U[j]);assert np.max(np.abs(pos(Y)-P0))<2e-9
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);st=next(x for x in sr['source']if x['id']=='v60DeltAnt')
def read(path,q,typ):
 raw=(path/q['name']).read_bytes();assert H(raw)==q['sha'];return np.frombuffer(raw,typ).reshape(-1,3)
V=read(R,pose['files']['v60DeltAnt'],'<f4').astype(float)/S;FA=read(R/'reference',st['files']['faces'],'<u4')
led=json.load(gzip.open(A/'v60DeltMid--v60DeltAnt-ledger.json.gz'));parentKeys={(q['parentA'],q['parentB'])for q in led['witnesses']};pairs=np.fromfile(A/'v60DeltMid--v60DeltAnt-pairs.u32','<u4').reshape(-1,2);pairs=np.array([(i,k)for i,k in pairs if (int(pa[i]),int(k))in parentKeys],dtype=int)
# Candidate face source centres in lattice and possible local supports.
cent=(X[F[pairs[:,0]]].mean(1)-z['lo'])/h;cell=np.floor(cent).astype(int);unique,counts=np.unique(cell,axis=0,return_counts=True);order=np.argsort(-counts);print('existing pairs',len(parentKeys),'child pairs',len(pairs),'target cells',len(unique),flush=True)
rig=pose['meta']['bones'];atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));ids={r['id']:r for r in atlas['verified']};spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
B=[]
for bone,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
 p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==ids[p.stem]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();out=r.GetOutput();v=vtk_to_numpy(out.GetPoints().GetData()).astype(float);bv=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];bf=vtk_to_numpy(out.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(out);q=rig[bone];rot=Rotation.from_quat(q['q']);bp=np.asarray(q['p'])/S;br=np.asarray(q['rest'])/S;M=nd.Mesh(bv,bf);reserve=np.zeros(len(X));mask=((X>=bv.min(0))&(X<=bv.max(0))).all(1);d0,*_=M.query(X[mask],threads=4);reserve[mask]=np.maximum(-d0,0)
 B.append((bone,bv,bf,rot,bp,br,M,reserve))
def sat(A,B,movable):
 ea=A[[1,2,0]]-A;eb=B[[1,2,0]]-B;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);ax=np.r_[na[None,:],nb[None,:],np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)]
 ln=np.linalg.norm(ax,axis=1);ax=ax[ln>1e-10]/ln[ln>1e-10,None];ax=np.r_[ax,-ax];a=A@ax.T;b=B@ax.T;rhs=b.min(0)-a.max(0);bound=b.min(0)-.015
 # Reject axis that would require moving a completely fixed vertex.
 good=np.ones(len(ax),bool)
 if not movable.all():good=(a[~movable]<=bound[None,:]+1e-10).all(0)
 if not good.any():return None
 q=np.argmax(np.where(good,rhs,-np.inf));return ax[q],float(bound[q]),float(rhs[q])
for attempt,k0 in enumerate(order[:6]):
 center=unique[k0]+.5;active=np.setdiff1d(np.flatnonzero(np.max(np.abs(coord-center),axis=1)<=2.3),fixed)
 if not len(active):continue
 mask=np.zeros(N,bool);mask[active]=True;affected=np.flatnonzero(mask[ia].any(1)|mask[ib].any(1));Q=J(Y,ia[affected],ib[affected],h);vals,GG=scalar(Q,True);loc=np.full(N,-1,int);loc[active]=np.arange(len(active));aa=loc[ia[affected]];bb=loc[ib[affected]]
 g=GG.transpose(0,1,3,2).reshape(-1,9)/h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(affected)*7),9)
 M0=coo_matrix((np.r_[g[la],-g[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(affected)*7,len(active)*3)).tocsr();rh0=(vals-lim).ravel();rh1=rh0-np.tile(margin,len(affected));nv=len(active)*3
 # Every affected source vertex.
 pts=np.flatnonzero((mask[j]&(w>1e-12)).any(1));sel=np.max(np.abs(cent-center),axis=1)<2.4;rows=[];cols=[];vv=[];rhs=[];cost=[];chosen=[]
 def row(nodes,ww,axis,bound,cost0):
  i=len(rhs)
  for n0,v in zip(nodes,ww):
   if loc[n0]<0:continue
   rows.extend([i]*3);cols.extend((3*loc[n0]+np.arange(3)).tolist());vv.extend((v*axis).tolist())
  rhs.append(float(bound));cost.append(float(cost0))
 for ci,ant in pairs[sel]:
  vs=F[ci];moving=(mask[j[vs]]&(w[vs]>1e-12)).any(1);q=sat(P0[vs],V[FA[ant]],moving)
  if q is None:continue
  ax,bound,gap=q
  if gap<-.9:continue # large overlaps not moved in this small experiment
  chosen.append((int(ci),int(ant),float(gap)))
  for i in vs:row(j[i],w[i],ax,bound-P0[i]@ax,1.)
 # protect all affected decoded source point bone depth relative to current
 # clearance/reserve, without pretending finite sample pass is all-surface.
 trust=.20
 for bone,bv,bf,rot,bp,br,M,reserve in B:
  Q0=rot.inv().apply(P0[pts]-bp)+br;near=((Q0>=bv.min(0)-trust*2)&(Q0<=bv.max(0)+trust*2)).all(1);ii=pts[near];Q0=Q0[near];d,f,bc,fl,_=M.query(Q0,threads=3);dep=np.maximum(-d,0)-reserve[ii];v=Q0-np.einsum('ij,ijk->ik',bc,bv[bf[f]]);norm=np.linalg.norm(v,axis=1);dr=rot.apply(v/np.maximum(norm[:,None],1e-15)*np.sign(d)[:,None])
  for q in np.flatnonzero(norm>1e-12):
   target=min(d[q],-reserve[ii[q]]-.085);row(j[ii[q]],w[ii[q]],-dr[q],d[q]-target,0.)
 if not chosen:continue
 AB=coo_matrix((vv,(rows,cols)),shape=(len(rhs),nv)).tocsr();allA=vstack([M0,M0,AB],format='csr');rh=np.r_[rh0,rh1,rhs];c=np.r_[np.zeros(len(rh0)),np.full(len(rh1),100.),cost];amp=np.asarray(abs(allA).sum(1)).ravel()*trust;keep=rh<amp+1e-10;allA=allA[keep];rh=rh[keep];c=c[keep]
 sl=np.flatnonzero(c>0);ns=len(sl);SS=coo_matrix((-np.ones(ns),(sl,np.arange(ns))),shape=(len(rh),ns)).tocsr();I=eye(nv,format='csr');Q0=csr_matrix((nv,ns));M=vstack([hstack([allA,SS,csr_matrix((len(rh),nv))]),hstack([I,Q0,-I]),hstack([-I,Q0,-I])],format='csr')
 q=linprog(np.r_[np.zeros(nv),c[sl],np.full(nv,.004)],A_ub=M,b_ub=np.r_[rh,np.zeros(nv*2)],bounds=[(-trust,trust)]*nv+[(0,None)]*ns+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':20})
 if not q.success:print('no LP',attempt,q.message,flush=True);continue
 delta=q.x[:nv].reshape(-1,3);out=None
 for alpha in [1.,.5,.25,.125,.0625,.03125]:
  U=Y.copy();U[active]+=delta*alpha;key,*_=evaluate(U)
  if key[0]:continue
  # independent local numerical bone points; don't allow a new/worse depth.
  P1=pos(U);ok=True
  for bone,bv,bf,rot,bp,br,M,reserve in B:
   u=rot.inv().apply(P0[pts]-bp)+br;v=rot.inv().apply(P1[pts]-bp)+br;sel0=((np.minimum(u,v)<=bv.max(0))&(np.maximum(u,v)>=bv.min(0))).all(1);ids0=pts[sel0];d0,*_=M.query(u[sel0],threads=3);d1,*_=M.query(v[sel0],threads=3);e0=np.maximum(-d0,0)-reserve[ids0];e1=np.maximum(-d1,0)-reserve[ids0]
   if np.any(e1>np.maximum(e0,.1)+1e-5):ok=False;break
  if ok and np.max(np.linalg.norm(U-Y,axis=1))>1e-7:out=(U,alpha);break
 if out is None:print('no finite safe',attempt,'chosen',len(chosen),flush=True);continue
 U,alpha=out;name='mid-existing-contact2130-c'+str(attempt);meta={k:z[k]for k in z.files};meta['field']=U;np.savez_compressed(D/(name+'.npz'),**meta);q=dict(scope=__doc__,seed=tag,centroid=center.tolist(),active=len(active),chosen=len(chosen),alpha=alpha,lp=float(q.fun),targetWitnesses=chosen,releaseReady=False);(G/(name+'.json')).write_text(json.dumps(q,indent=2));print('finite proposal',name,q['chosen'],alpha,flush=True)
 if time.time()-ts>240:break
for *_,M,res in B:M.close()
