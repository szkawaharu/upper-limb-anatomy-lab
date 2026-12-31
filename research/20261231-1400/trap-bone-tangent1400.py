"""Contact-aware material chart refinement of feasible high135 upper
trapezius. Exact unchanged true owner node groups, whole ambient shape,
volume, monotone gates. Dynamic closed-bone raw source point-depth
objective plus historical shape guide; no newly adverse relative to the
initial chart in selected source sample region. Independent whole-body
and exact source splits still required. No anatomy release claim."""
from pathlib import Path
import numpy as np,sys,json,hashlib,importlib.util,time,gzip,re
from types import SimpleNamespace
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
t=load('tr','research/20261231-1400/trap-grid-screen1400.py');ar=load('ar','research/20261231-1000/component-grid-area1000.py');nd=load('nd','research/20261231-1330/native-depth1330.py');g=t.g;X=t.X;F=t.F;C=t.C;D=t.D;H=t.H;S=t.S
seed=sys.argv[1];iters=int(sys.argv[2]);tag=seed+'-boneguard';ts=time.time();z=np.load(D/(seed+'.npz'));lo,n,h,Y,T=z['lo'],z['n'],float(z['step']),z['field'].copy(),z['referenceRotation'];fixed=np.sort(np.r_[z['pinTrunk'],z['pinClavicle']]);node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node);ia,ib=g.tetra_edges(n);surf=np.ones(len(ia),bool)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda v:np.concatenate([v,v[E].mean(1),v[F].mean(1)])
X0=sample(X);old=sample(t.Y);jj,ww=g.weights(X0,lo,n,h);nraw=len(X);jraw,wraw=jj[:nraw],ww[:nraw]
area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=nraw);mass*=1000/mass.sum()
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});rr=json.load(gzip.open('research/20261231-0330/stock-broad-receipt0330.json.gz'));rig=next(x['meta']['bones']for x in rr['poses']if x['angle']==135)
def pos(Y):return np.einsum('ij,ijk->ik',ww,Y[jj])
def scatter(j,w,G):
 v=(w[:,:,None]*G[:,None,:]).reshape(-1,3);return np.stack([np.bincount(j.ravel(),weights=v[:,k],minlength=N)for k in range(3)],1)
P0=pos(Y)
class Bone:
 def __init__(self,b,fn):
  self.b=b;p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idmap[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();a=r.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a);self.V=v;self.F=f;self.lo=v.min(0);self.hi=v.max(0);self.rot=Rotation.from_quat(rig[b]['q'])if b in rig else Rotation.identity();self.p=np.array(rig[b]['p'])/S if b in rig else np.zeros(3);self.rest=np.array(rig[b]['rest'])/S if b in rig else np.zeros(3)
  xx=self.back(P0);oo=self.back(old);near=lambda q:np.all((q>=self.lo-10)&(q<=self.hi+10),axis=1)
  self.ids=np.flatnonzero(near(xx)|near(oo));self.valid=bool(len(self.ids))
  if not self.valid:return
  self.mesh=nd.Mesh(v,f);sel=self.ids;self.reserve=np.maximum(-self.query(X0[sel])[0],0);self.old=np.maximum(-self.query(oo[sel])[0],0)-self.reserve;self.init=np.maximum(-self.query(xx[sel])[0],0)-self.reserve;self.limit=np.maximum(self.init,.1);self.last=None
 def back(self,v):return self.rot.inv().apply(v-self.p)+self.rest
 def query(self,Q):
  d,f,bc,flag,wind=self.mesh.query(Q,threads=2);assert not np.any((flag!=0)&(np.abs(d)>.001)),(self.b,np.unique(flag,return_counts=True));return d,f,bc,flag
 def get(self,P,grad=False):
  Q=self.back(P[self.ids]);d,f,bc,flag=self.query(Q);dep=np.maximum(-d,0)-self.reserve;ex=np.maximum(dep-.1,0);new=np.maximum(dep-np.maximum(self.old,.1),0)
  val=float(ex@ex+4*(new@new));q={'bone':self.b,'bad':int((dep>.1).sum()),'newVsChart':int(((dep>.1)&(self.init<=.1)).sum()),'newVsOld':int(((dep>.1)&(self.old<=.1)).sum()),'severitySquared':float(ex@ex),'historicalWorseSeverity':float(new@new),'maxExtraMm':float(dep.max(initial=0)),'loss':val}
  if not grad:return q
  rows=np.flatnonzero(ex+4*new>0);near=np.einsum('ij,ijk->ik',bc[rows],self.V[self.F[f[rows]]]);delta=Q[rows]-near;dr=delta/np.maximum(np.linalg.norm(delta,axis=1)[:,None],1e-15)*np.sign(d[rows,None]);G=-2*(ex+4*new)[rows,None]*self.rot.apply(dr)
  self.last=(Q,d,f,bc,flag)
  return q,scatter(jj[self.ids[rows]],ww[self.ids[rows]],G)
B=[]
for b,fn in bones.items():
 x=Bone(b,fn)
 if x.valid:B.append(x)
print('bone near sets',[(x.b,len(x.ids),int((x.init>.1).sum()))for x in B],flush=True)
def metrics(Y,grad=False):
 P=pos(Y);J=g.J(Y,ia,ib,h);a=ar.met(J);J0=T.T@J;v=np.linalg.eigvalsh((J0+J0.transpose(0,2,1))*.5)[:,0];fit=P[:nraw]-t.Y;fl=float(np.sum(mass[:,None]*fit*fit));rows=[];GG=np.zeros_like(Y)
 for b in B:
  if grad:q,G=b.get(P,True);GG+=G
  else:q=b.get(P)
  rows.append(q)
 loss=12*sum(x['loss']for x in rows)+.6*fl
 q={'material':{**a,'monoMin':float(v.min()),'monoBad':int((v<.012).sum())},'boneRows':rows,'bad':sum(x['bad']for x in rows),'newVsChart':sum(x['newVsChart']for x in rows),'newVsOld':sum(x['newVsOld']for x in rows),'boneSeverity':sum(x['severitySquared']for x in rows),'maxBoneExtraMm':max(x['maxExtraMm']for x in rows),'fitRMSMm':float(np.sqrt(fl/1000)),'loss':loss}
 if grad:
  GG=12*GG+.6*scatter(jraw,wraw,2*mass[:,None]*fit);GG[fixed]=0;return q,{0:GG}
 return q
def good(q):return not(q['material']['badTets']or q['material']['monoBad']or q['newVsChart'])
ch=SimpleNamespace(ia=ia,ib=ib,surf=surf,V=np.zeros((0,0)),support=np.empty(0,int),fixed=fixed);m=SimpleNamespace(g=g,h=h,charts={0:ch},offset=np.array([0,N]),flatten=lambda V:V[0].ravel())
def extra(YY,trust,inequality,off):
 nmono=0;npoint=0;JJ=g.J(YY[0],ia,ib,h);A=T.T@JJ;ev,V=np.linalg.eigh((A+A.transpose(0,2,1))*.5)
 for i,j in zip(*np.where(ev<.04+6*trust/h)):
  e=V[i,:,j];grad=T@np.outer(e,e);gg=-grad.T/h;aa=3*ia[i,:,None]+np.arange(3);bb=3*ib[i,:,None]+np.arange(3);inequality(np.r_[aa.ravel(),bb.ravel()],np.r_[-gg.ravel(),gg.ravel()],float(ev[i,j]-.014));nmono+=1
 for b in B:
  Q,d,f,bc,flag=b.last;slack=d+b.reserve+.1;sel=np.flatnonzero((b.init<=.1)&(slack<np.sqrt(3)*trust+.03)&(flag==0)&(np.abs(d)>1e-8))
  if not len(sel):continue
  ids=b.ids[sel];near=np.einsum('ij,ijk->ik',bc[sel],b.V[b.F[f[sel]]]);r=Q[sel]-near;G=b.rot.apply(r/np.maximum(np.linalg.norm(r,axis=1)[:,None],1e-15)*np.sign(d[sel,None]))
  for i,j,k in zip(ids,sel,G):
   c=3*jj[i,:,None]+np.arange(3);v=-ww[i,:,None]*k;inequality(c.ravel(),v.ravel(),max(0.,float(slack[j])-.0002));npoint+=1
 return {'monoRows':nmono,'bonePointGuardRows':npoint}
m.extraInequalities=extra
tm=load('tm','research/20261231-1030/tangent-step1030.py');s=Path('research/20261231-1030/tangent-step1030.py').read_text().replace(" A=coo_matrix((vu,(ru,cu))"," extra=m.extraInequalities(Y,trust,inequality,off)\n for c,x in m.charts.items():\n  for j in x.fixed:\n   for k in range(3):equality([3*int(j)+k],[1.])\n A=coo_matrix((vu,(ru,cu))").replace("'variables':N,","'variables':N,'extraGuard':extra,");exec(compile(s,'trap-bone-guard-tangent','exec'),tm.__dict__)
initial=metrics(Y);assert good(initial);hist=[{'iteration':0,**initial}];trust=.6;print(tag,'init',initial['bad'],initial['newVsOld'],initial['fitRMSMm'],initial['loss'],flush=True)
for it in range(1,iters+1):
 q,G=metrics(Y,True);d,lp=tm.lp_direction(m,{0:Y},G,{},trust,.0005)
 if d is None:hist.append({'iteration':it,'alpha':0,'LP':lp,**q});trust*=.5;continue
 d=d.reshape(-1,3);alpha=1;ok=False
 for _ in range(7):
  U=Y+alpha*d;U[fixed]=Y[fixed];v=metrics(U)
  if good(v)and v['loss']<q['loss']-1e-7 and v['boneSeverity']<=q['boneSeverity']+1e-7:ok=True;break
  alpha*=.5
 if ok:Y=U;trust=min(1.2,max(.02,trust*max(.5,min(1.3,alpha*2))))
 else:v=q;alpha=0;trust*=.5
 hist.append({'iteration':it,'alpha':alpha,'LP':lp,**v});print(tag,it,'alpha',alpha,'bad',v['bad'],'newOld',v['newVsOld'],'sev',round(v['boneSeverity'],3),'fit',round(v['fitRMSMm'],3),'trust',round(trust,3),'sec',round(time.time()-ts),flush=True)
 if trust<.025 or time.time()-ts>350:break
q=metrics(Y);assert good(q)and np.array_equal(Y[fixed],z['field'][fixed]);p=(pos(Y)[:nraw]*S).astype('<f4');assert np.array_equal(p[C!=0],t.target[C!=0]);f=D/(tag+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=Y,referenceRotation=T,position=p,pinTrunk=z['pinTrunk'],pinClavicle=z['pinClavicle'])
out={'scope':__doc__,'initial':initial,'history':hist,'final':q,'fieldSHA':H(Y.tobytes()),'fileSHA':H(f.read_bytes()),'positionSHA':H(p.tobytes()),'seconds':time.time()-ts,'releaseReady':False};(D/(tag+'.json')).write_text(json.dumps(out,indent=2));print(tag,'DONE',q['bad'],q['newVsOld'],q['fitRMSMm'],flush=True)
for b in B:b.mesh.close()
