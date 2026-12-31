"""Target three small high135 H4 source zones where H8 support bound
residual contact. All true owner support nodes locked; other nodes
outside the local optimization set byte unchanged. Dense original and
conforming source surface samples on affected tetrahedra, all82 bones.
Exact contact and whole surface still independent; no release."""
from pathlib import Path
from types import SimpleNamespace
import numpy as np,json,hashlib,sys,time,importlib.util,re,itertools
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
nd=load('nd','research/20261231-1330/native-depth1330.py')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);g=SimpleNamespace(J=J)
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')])
seed='middle-high-a135-h4-1830-nestedguard-localbone1830-dense2-near1830';tag=seed+'-bonefix1830';z=np.load(D/(seed+'.npz'));lo,n,h=z['lo'],z['n'],float(z['step']);Y0=z['field'];T=z['referenceRotation'];pins=z['pinScapula']
q=json.load(open('../grid1830/middle-tight/tight-bone-all-1700.json'));assert q['mode']==seed;pts=np.unique(np.array([x['sourceMm']for r in q['rows']for x in r['adverseWitnesses']]),axis=0);assert len(pts)==1;ji,wi=weights(pts,lo,n,h);w=[dict(sourceMm=p.tolist(),support=j.tolist(),weights=v.tolist())for p,j,v in zip(pts,ji,wi)]
core=np.unique([i for x in w for i,a in zip(x['support'],x['weights'])if a>1e-12]);core=np.setdiff1d(core,pins)
ij=np.stack(np.unravel_index(core,n),1);near=np.array(list(itertools.product([-1,0,1],repeat=3)));xyz=(ij[:,None,:]+near).reshape(-1,3);xyz=xyz[((xyz>=0)&(xyz<n)).all(1)]
mov=np.setdiff1d(np.unique(np.ravel_multi_index(xyz.T,n)),pins)
ia,ib=tetra_edges(n);act=(np.isin(ia,mov)|np.isin(ib,mov)).any(1);union=np.unique(np.r_[ia[act].ravel(),ib[act].ravel()]);a0=np.searchsorted(union,ia[act]);b0=np.searchsorted(union,ib[act]);fixed=np.flatnonzero(~np.isin(union,mov));N=len(union);Y=Y0[union].copy();initial=Y.copy()
print('core',len(core),'free',len(mov),'node subset',N,'affected material tets',int(act.sum()),flush=True)
# Source mesh point sample in all tetra with a movable node, no omitted raw adverse.
K=D/'middle-canonical-partition-h4-p000';q=np.load(K/'middle-canonical-partition1430.npz');X=q['source']/S;F=q['faces'];jj0,ww0=weights(X,lo,n,h);activeV=(np.isin(jj0,mov)&(ww0>1e-14)).any(1);FF=F[activeV[F].any(1)]
E=np.unique(np.sort(FF[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
raw=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-rest64.bin','<f8').reshape(-1,3)/S;rf=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-faces.bin','<u4').reshape(-1,3);re0=np.unique(np.sort(rf[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
Xall=np.unique(np.r_[X[np.unique(FF)],X[E].mean(1),X[FF].mean(1),raw,raw[re0].mean(1),raw[rf].mean(1),np.array([x['sourceMm']for x in w])],axis=0)
j,W=weights(Xall,lo,n,h);sel=(np.isin(j,mov)&(W>1e-14)).any(1);X0=Xall[sel];j=j[sel];W=W[sel];assert np.all(np.isin(j[W>1e-14],union));jj=np.searchsorted(union,j.clip(min=union[0],max=union[-1]));jj=np.minimum(jj,N-1);assert np.all(union[jj[W>1e-14]]==j[W>1e-14])
print('local dense samples',len(X0),flush=True)
def pos(U):return np.einsum('ij,ijk->ik',W,U[jj])
P0=pos(Y)
sr=json.load(open(R/'receipt.json'));rig=next(x['meta']['bones']for x in sr['poses']if x['angle']==135)
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
def scatter(j,w,v):
 x=(w[:,:,None]*v[:,None,:]).reshape(-1,3);return np.stack([np.bincount(j.ravel(),weights=x[:,k],minlength=N)for k in range(3)],1)
class Bone:
 def __init__(self,b,fn):
  self.b=b;p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idx[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();a=r.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a);self.V=v;self.F=f;self.rot=Rotation.from_quat(rig[b]['q'])if b in rig else Rotation.identity();self.p=np.array(rig[b]['p'])/S if b in rig else np.zeros(3);self.rest=np.array(rig[b]['rest'])/S if b in rig else np.zeros(3)
  Q=self.back(P0);self.ids=np.flatnonzero(((Q>=v.min(0)-5)&(Q<=v.max(0)+5)).all(1));self.valid=bool(len(self.ids))
  if self.valid:self.mesh=nd.Mesh(v,f);self.reserve=np.maximum(-self.query(X0[self.ids])[0],0);self.init=np.maximum(-self.query(Q[self.ids])[0],0)-self.reserve
 def back(self,v):return self.rot.inv().apply(v-self.p)+self.rest
 def query(self,Q):
  d,f,bc,flag,_=self.mesh.query(Q,threads=2);assert not np.any((flag!=0)&(np.abs(d)>1e-6));return d,f,bc,flag
 def get(self,P,grad=False):
  Q=self.back(P[self.ids]);d,f,bc,flag=self.query(Q);dep=np.maximum(-d,0)-self.reserve
  ex=np.maximum(dep-.093,0);neu=np.maximum(dep-np.maximum(self.init,.1),0);row=dict(bone=self.b,bad=int((dep>.1).sum()),new=int(((dep>.1)&(self.init<=.1)).sum()),severity=float(np.maximum(dep-.1,0)@np.maximum(dep-.1,0)),maxExtraMm=float(dep.max(initial=0)),loss=float(ex@ex+.1*ex.sum()+4*neu@neu))
  if not grad:return row
  sel=np.flatnonzero(ex+neu>0);near=np.einsum('ij,ijk->ik',bc[sel],self.V[self.F[f[sel]]]);dd=Q[sel]-near;dr=self.rot.apply(dd/np.maximum(np.linalg.norm(dd,axis=1)[:,None],1e-15)*np.sign(d[sel,None]));gg=-(2*ex[sel]+.1*(ex[sel]>0)+8*neu[sel])[:,None]*dr;self.last=(Q,d,f,bc,flag);return row,scatter(jj[self.ids[sel]],W[self.ids[sel]],gg)
B=[Bone(b,fn)for b,fn in bones.items()];B=[b for b in B if b.valid];print('bone near',[(b.b,len(b.ids),int((b.init>.1).sum()))for b in B],flush=True)
def metric(U,grad=False):
 P=pos(U);A=J(U,a0,b0,h);q=met(A);Z=T.T@A;ev=np.linalg.eigvalsh((Z+Z.transpose(0,2,1))*.5)[:,0];q.update(monoMin=float(ev.min()),monoBad=int((ev<.012).sum()))
 rows=[];G=np.zeros_like(U)
 for b in B:
  x=b.get(P,grad)
  if grad:row,gg=x;G+=gg
  else:row=x
  rows.append(row)
 loss=sum(x['loss']for x in rows)+.001*np.sum((U-initial)**2);r=dict(material=q,bones=rows,loss=loss,bad=sum(x['bad']for x in rows),new=sum(x['new']for x in rows),severity=sum(x['severity']for x in rows))
 if grad:G+=.002*(U-initial);G[fixed]=0;return r,{0:G}
 return r
ch=SimpleNamespace(ia=a0,ib=b0,surf=np.ones(len(a0),bool),V=np.zeros((0,0)),support=np.empty(0,int),fixed=fixed);m=SimpleNamespace(g=g,h=h,charts={0:ch},offset=np.array([0,N]),flatten=lambda V:V[0].ravel())
def extra(YY,trust,inequality,off):
 U=YY[0];A=T.T@J(U,a0,b0,h);ev,V=np.linalg.eigh((A+A.transpose(0,2,1))*.5);nm=0;nb=0
 for i,j in zip(*np.where(ev<.04+6*trust/h)):
  e=V[i,:,j];gg=-(T@np.outer(e,e)).T/h;aa=3*a0[i,:,None]+np.arange(3);bb=3*b0[i,:,None]+np.arange(3);inequality(np.r_[aa.ravel(),bb.ravel()],np.r_[-gg.ravel(),gg.ravel()],float(ev[i,j]-.014));nm+=1
 for b in B:
  Q,d,f,bc,flag=b.last;slack=d+b.reserve+.1;sel=np.flatnonzero((b.init<=.1)&(slack<np.sqrt(3)*trust+.03)&(flag==0)&(np.abs(d)>1e-8))
  if not len(sel):continue
  si=b.ids[sel];near=np.einsum('ij,ijk->ik',bc[sel],b.V[b.F[f[sel]]]);x=Q[sel]-near;Gd=b.rot.apply(x/np.maximum(np.linalg.norm(x,axis=1)[:,None],1e-15)*np.sign(d[sel,None]))
  for i,j,k in zip(si,sel,Gd):
   c=3*jj[i,:,None]+np.arange(3);v=-W[i,:,None]*k;inequality(c.ravel(),v.ravel(),max(0.,float(slack[j])-.0001));nb+=1
 return dict(monoRows=nm,boneRows=nb)
m.extraInequalities=extra
tm=load('tm','research/20261231-1030/tangent-step1030.py');s=Path('research/20261231-1030/tangent-step1030.py').read_text().replace(" A=coo_matrix((vu,(ru,cu))"," extra=m.extraInequalities(Y,trust,inequality,off)\n for c,x in m.charts.items():\n  for j in x.fixed:\n   for k in range(3):equality([3*int(j)+k],[1.])\n A=coo_matrix((vu,(ru,cu))").replace("'variables':N,","'variables':N,'extraGuard':extra,");exec(compile(s,'local-guard','exec'),tm.__dict__)
q=metric(Y);hist=[q];trust=.025;print('initial',q,flush=True)
for it in range(1,31):
 q,G=metric(Y,True);d,lp=tm.lp_direction(m,{0:Y},G,{},trust,.00015)
 if d is None:trust*=.5;continue
 d=d.reshape(-1,3);alpha=1.;ok=False
 for _ in range(8):
  U=Y+alpha*d;U[fixed]=Y[fixed];r=metric(U)
  if not(r['material']['badTets']or r['material']['monoBad']or r['new'])and r['loss']<q['loss']-1e-9 and r['severity']<=q['severity']+1e-9:ok=True;break
  alpha*=.5
 if ok:Y=U;trust=min(.35,max(.006,trust*max(.5,min(1.25,alpha*2))))
 else:r=q;alpha=0;trust*=.5
 hist.append(dict(iteration=it,alpha=alpha,LP=lp,**r));print(it,alpha,r['bad'],r['new'],r['severity'],r['loss'],trust,flush=True)
 if r['bad']==0 or trust<.005 or time.time()-ts>260:break
V=Y0.copy();V[union]=Y;assert np.array_equal(V[pins],Y0[pins])and np.array_equal(V[np.setdiff1d(np.arange(len(V)),mov)],Y0[np.setdiff1d(np.arange(len(V)),mov)])
m0=met(J(V,ia,ib,h));A=T.T@J(V,ia,ib,h);m0['monoBad']=int((np.linalg.eigvalsh((A+A.transpose(0,2,1))*.5)[:,0]<.012).sum());assert not(m0['badTets']or m0['monoBad'])
np.savez_compressed(D/(tag+'.npz'),lo=lo,n=n,step=h,field=V,referenceRotation=T,pinScapula=pins)
(D/(tag+'.json')).write_text(json.dumps(dict(scope=__doc__,seed=seed,history=hist,final=metric(Y),globalMaterial=m0,changedNodes=int(np.any(V!=Y0,axis=1).sum()),maxNodeMoveMm=float(np.linalg.norm(V-Y0,axis=1).max()),fieldSHA=H(V.tobytes()),seconds=time.time()-ts,releaseReady=False),indent=2))
for b in B:b.mesh.close()
