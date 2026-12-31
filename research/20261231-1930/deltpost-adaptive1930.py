"""Multi-view silhouette constrained high135 posterior deltoid refinement. Exact unchanged true owner node groups, whole ambient shape,
volume, monotone gates. Dynamic closed-bone raw source point-depth
objective plus historical shape guide; no newly adverse relative to the
initial chart in selected source sample region. Independent whole-body
and exact source splits still required. No anatomy release claim."""
from pathlib import Path
import numpy as np,sys,json,hashlib,importlib.util,time,gzip,re,itertools,os
from types import SimpleNamespace
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m

D=Path('../grid1400');H=lambda b:hashlib.sha256(b).hexdigest();S=.00555;t=SimpleNamespace();nd=load('nd','research/20261231-1330/native-depth1330.py')
gs=Path('research/20261231-1000/component-grid1000.py').read_text();exec(gs[gs.index('def weights('):gs.index('def locks(')]);exec(gs[gs.index('def tetra_edges('):gs.index('def metrics(')]);g=SimpleNamespace(weights=weights,tetra_edges=tetra_edges,J=J)
gs=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(gs[gs.index('def met('):gs.index('def proj(')]);ar=SimpleNamespace(met=met)
R=Path('/tmp/stock-component1000');P=Path('../grid1500/deltoid-raw');k='v60DeltPost';sr=json.load(open(R/'receipt.json'));st=next(x for x in sr['source']if x['id']==k);p0=next(x for x in sr['poses']if x['angle']==135);rf=st['files'];X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);parent=np.fromfile(P/f'{k}-parent.bin','<u4');w=np.fromfile(R/'reference'/rf['weights']['name'],'<f4');c=np.fromfile(R/'reference'/rf['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;v=np.fromfile(R/p0['files'][k]['name'],'<f4').reshape(-1,3).astype(float)/S;C=w[parent]==1
t.Y=X+v[parent]-c[parent];rig0=p0['meta']['bones']['humerus'];t.Y[C]=Rotation.from_quat(rig0['q']).apply(X[C]-np.array(rig0['rest'])/S)+np.array(rig0['p'])/S;t.target=(t.Y*S).astype('<f4')
seed=sys.argv[1];iters=int(sys.argv[2]);tag=seed+'-adaptive1930';ts=time.time();z=np.load(D/(seed+'.npz'));lo,n,h,Y,T=z['lo'],z['n'],float(z['step']),z['field'].copy(),z['referenceRotation'];ownerFixed=np.sort(z['pinHumerus'])
tip=json.load(open('research/20261231-1900/high-tip-layer1900.json'));T0=np.array([x['sourcePointMm']for r in tip['rows']if r['angle']==135 for x in r['tipWitnesses']if x['muscle']=='v60DeltPost']);assert len(T0)>0
tj,tw=g.weights(T0,lo,n,h);tempFixed=np.unique(tj[tw>1e-12]);fixed=np.union1d(ownerFixed,tempFixed)
print('original owner support',len(ownerFixed),'temporary tip retention nodes',len(tempFixed),flush=True)
node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node);ia,ib=g.tetra_edges(n);surf=np.ones(len(ia),bool)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);sample=lambda v:np.concatenate([v,v[E].mean(1),v[F].mean(1)])
X0=sample(X);old=sample(t.Y);jj,ww=g.weights(X0,lo,n,h);nraw=len(X);jraw,wraw=jj[:nraw],ww[:nraw]
area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=nraw);mass*=1000/mass.sum()
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idmap={r['id']:r for r in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});rr=json.load(open('/tmp/stock-component1000/receipt.json'));rig=next(x['meta']['bones']for x in rr['poses']if x['angle']==135)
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

rv=T0; rj,rw=g.weights(rv,lo,n,h);rt=np.einsum('ij,ijk->ik',rw,Y[rj]);rm=1000./len(rv)
def rayMetric(Y,grad=False):
 P=np.einsum('ij,ijk->ik',rw,Y[rj]);d=P-rt;v=float(np.sum(d*d)*rm);q={'loss':v,'rmsMm':float(np.sqrt(v/1000))}
 if grad:return q,scatter(rj,rw,2*rm*d)
 return q

class Neighbor:
 def __init__(self,k):
  O=D/(seed+'-parts');P=D/(seed+'-part');r0=json.load(open(P/'receipt.json'));Xsp=np.fromfile(P/'deltpost-source-mm.bin','<f8').reshape(-1,3);Fsp=np.fromfile(P/'deltpost-faces.bin','<u4').reshape(-1,3);parents=np.fromfile(P/'deltpost-parents.bin','<u4');assert H(Xsp.tobytes())==r0['sourceMmSHA']and H(Fsp.tobytes())==r0['facesSHA']and H(parents.tobytes())==r0['parentSHA']
  r=json.load(gzip.open(O/('v60DeltPost--'+k+'-ledger.json.gz')));assert r['unresolved']==0 and r['positionASHA']==r0['decodedSHA'] and r['faceASHA']==r0['facesSHA']
  pairs=np.fromfile(O/('v60DeltPost--'+k+'-pairs.u32'),'<u4').reshape(-1,2);key=lambda a,b:(a.astype(np.uint64)<<np.uint64(32))|b.astype(np.uint64);K=np.array([(x['parentA']<<32)|x['parentB']for x in r['witnesses']],np.uint64)
  if k in ('v59TrapUpper','v59TrapMiddle'):
   v=(O/(k+'-decoded.bin')).read_bytes();f=(O/(k+'-faces.bin')).read_bytes();pb=np.fromfile(O/(k+'-parents.bin'),'<u4');dtype='<f8'
  else:
   root=Path('/tmp/stock-component1000');sr=json.load(open(root/'receipt.json'));pr=next(x for x in sr['poses']if x['angle']==135);rec=next(x for x in sr['source']if x['id']==k);f=(root/'reference'/rec['files']['faces']['name']).read_bytes();v=(root/pr['files'][k]['name']).read_bytes();pb=np.arange(len(f)//12,dtype=np.uint32);dtype='<f4'
  assert H(f)==r['faceBSHA'] and H(v)==r['positionBSHA'];pairs=pairs[np.isin(key(parents[pairs[:,0]],pb[pairs[:,1]]),K)];assert len(pairs)>0
  Bv=np.frombuffer(v,dtype).reshape(-1,3).astype(float)/S;FB=np.frombuffer(f,'<u4').reshape(-1,3);V,inv=np.unique(Fsp[pairs[:,0]].ravel(),return_inverse=True);self.ix=inv.reshape(-1,3);self.j,self.w=g.weights(Xsp[V],lo,n,h);self.B=Bv[FB[pairs[:,1]]];self.k=k;self.parents=len(K);self.weight=1000./len(self.ix)*(2 if k=='v58RhomboidMajor' else 1)
 def metric(self,Y,grad=False):
  P=np.einsum('ij,ijk->ik',self.w,Y[self.j]);a=P[self.ix];b=self.B;ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1])
  ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);n=np.linalg.norm(ax,axis=2);valid=n>1e-13;ax/=np.maximum(n[:,:,None],1e-13)
  ap=np.einsum('nvc,nkc->nvk',a,ax);bp=np.einsum('nvc,nkc->nvk',b,ax);v=np.where(np.c_[valid,valid],np.c_[ap.max(1)-bp.min(1),bp.max(1)-ap.min(1)],np.inf);r=np.arange(len(a));i=v.argmin(1);d=v[r,i];K=ax.shape[1];dep=np.maximum(d+.15,0);loss=float(self.weight*dep@dep);q={'neighbor':self.k,'witnessParentPairs':self.parents,'witnessChildPairs':len(d),'proxyOverlap':int((d>0).sum()),'proxyMarginViolation':int((dep>0).sum()),'proxyLoss':loss}
  if not grad:return q
  direction=ax[r,i%K]*np.where(i<K,1.,-1.)[:,None];j=np.where(i<K,np.argmax(ap[r,:,i%K],axis=1),np.argmin(ap[r,:,i%K],axis=1));ix=self.ix[r,j];G=np.zeros_like(P);np.add.at(G,ix,2*self.weight*dep[:,None]*direction);return q,scatter(self.j,self.w,G)
neighbors=[Neighbor(k)for k in ['v59Lat']]
print('mixed witnesses',[(x.k,x.parents,len(x.ix))for x in neighbors],flush=True)
exec(compile(Path('research/20261231-1930/screen-contour-addon1930.py').read_text(),'screen-contour','exec'))
exec(compile(Path('research/20261231-1930/adaptive-scapula-guard1930.py').read_text(),'adaptive-reserve','exec'))
def metrics(Y,grad=False):
 P=pos(Y);J=g.J(Y,ia,ib,h);a=ar.met(J);J0=T.T@J;v=np.linalg.eigvalsh((J0+J0.transpose(0,2,1))*.5)[:,0];fit=P[:nraw]-t.Y;fl=float(np.sum(mass[:,None]*fit*fit));rows=[];GG=np.zeros_like(Y)
 for b in B:
  if grad:q,G=b.get(P,True);GG+=G
  else:q=b.get(P)
  rows.append(q)
 if grad:rRay,G=rayMetric(Y,True);GG+=.5/12*G
 else:rRay=rayMetric(Y)
 contacts=[]
 for neigh in neighbors:
  if grad:r0,G=neigh.metric(Y,True);GG+=1.0*G
  else:r0=neigh.metric(Y)
  contacts.append(r0)
 contactLoss=sum(r0['proxyLoss']for r0 in contacts)
 if grad:vis,VG=screen.metric(Y,True);cv,CG=coverage.metric(Y,True);ad,AG=adaptive.metric(Y,True)
 else:vis=screen.metric(Y);cv=coverage.metric(Y);ad=adaptive.metric(Y)
 loss=12*sum(x['loss']for x in rows)+.4*fl+.5*rRay['loss']+12*contactLoss+0.01*vis['loss']+.01*cv['loss']+2.e7*ad['loss']
 q={'material':{**a,'monoMin':float(v.min()),'monoBad':int((v<.012).sum())},'boneRows':rows,'bad':sum(x['bad']for x in rows),'newVsChart':sum(x['newVsChart']for x in rows),'newVsOld':sum(x['newVsOld']for x in rows),'boneSeverity':sum(x['severitySquared']for x in rows),'maxBoneExtraMm':max(x['maxExtraMm']for x in rows),'fitRMSMm':float(np.sqrt(fl/1000)),'rayFit':rRay,'contactProxy':contacts,'contactProxyLoss':contactLoss,'screen':vis,'coverage':cv,'adaptive':ad,'loss':loss}
 if grad:
  GG=12*GG+.4*scatter(jraw,wraw,2*mass[:,None]*fit)+.01*VG+.01*CG+2.e7*AG;GG[fixed]=0;return q,{0:GG}
 return q
def good(q):return not(q['material']['badTets']or q['material']['monoBad']or q['newVsChart'] or q['adaptive']['bad'])
ch=SimpleNamespace(ia=ia,ib=ib,surf=surf,V=np.zeros((0,0)),support=np.empty(0,int),fixed=fixed);m=SimpleNamespace(g=g,h=h,charts={0:ch},offset=np.array([0,N]),flatten=lambda V:V[0].ravel())

class NearGuard:
 def __init__(self):
  self.O=D/(seed+'-parts');P=D/(seed+'-part');r=json.load(open(P/'receipt.json'));Xsp=np.fromfile(P/'deltpost-source-mm.bin','<f8').reshape(-1,3);self.F=np.fromfile(P/'deltpost-faces.bin','<u4').reshape(-1,3);self.pa=np.fromfile(P/'deltpost-parents.bin','<u4');assert H(Xsp.tobytes())==r['sourceMmSHA']and H(self.F.tobytes())==r['facesSHA']and H(self.pa.tobytes())==r['parentSHA'];self.j,self.w=g.weights(Xsp,lo,n,h);self.af=P/'deltpost-faces.bin';import os;self.out=D/(tag+'-near-dynamic-'+str(os.getpid())+'.f64');self.pairs=D/(tag+'-near-dynamic-'+str(os.getpid())+'.u32');self.neighbors=[]
  root=Path('/tmp/stock-component1000');sr=json.load(open(root/'receipt.json'));pr=next(x for x in sr['poses']if x['angle']==135)
  for rec in sr['source']:
   k=rec['id']
   if k=='v60DeltPost':continue
   led=json.load(gzip.open(self.O/('v60DeltPost--'+k+'-ledger.json.gz')));assert led['unresolved']==0 and led['positionASHA']==r['decodedSHA']and led['faceASHA']==r['facesSHA']
   K=np.array([(x['parentA']<<32)|x['parentB']for x in led['witnesses']],np.uint64)
   if k in ('v59TrapUpper','v59TrapMiddle'):
    bp=self.O/(k+'-decoded.bin');bf=self.O/(k+'-faces.bin');pb=np.fromfile(self.O/(k+'-parents.bin'),'<u4');dtype='<f8';arg='f64:'+str(bp)
   else:
    bp=root/pr['files'][k]['name'];bf=root/'reference'/rec['files']['faces']['name'];pb=np.arange(bf.stat().st_size//12,dtype=np.uint32);dtype='<f4';arg=str(bp)
   v=bp.read_bytes();f=bf.read_bytes();assert H(v)==led['positionBSHA']and H(f)==led['faceBSHA'];Bv=np.frombuffer(v,dtype).reshape(-1,3).astype(float)/S;FB=np.frombuffer(f,'<u4').reshape(-1,3);self.neighbors.append((k,arg,str(bf),Bv,FB,pb,K))
 def constraints(self,U,trust,inequality):
  import subprocess
  P=np.einsum('ij,ijk->ik',self.w,U[self.j]);(P*S).astype('<f8').tofile(self.out);active=np.zeros(len(U),bool);active[np.asarray(m.localCols)//3]=True;vf=(active[self.j]&(self.w>1e-14)).any(1);af=vf[self.F].any(1)
  counts=[];faidx=np.flatnonzero(af);faFile=self.af.parent/(tag+'-activefaces.u32');self.F[faidx].astype('<u4').tofile(faFile);AV=np.unique(self.F[faidx]);A0=P[AV]
  for k,arg,bf,Bv,FB,pb,K in self.neighbors:
   if np.any(A0.max(0)+trust+1e-6<Bv.min(0))or np.any(Bv.max(0)+trust+1e-6<A0.min(0)):continue
   # includes every possible close pair within per-axis trust plus
   # roundoff reserve. Near-pair output is a conservative superset.
   out=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(self.out),str(faFile),arg,bf,str(self.pairs),str(trust*S+1e-10)],text=True));pairs=np.fromfile(self.pairs,'<u4').reshape(-1,2);assert len(pairs)==out['exactCandidates'];pairs[:,0]=faidx[pairs[:,0]];total=len(pairs)
   key=(self.pa[pairs[:,0]].astype(np.uint64)<<np.uint64(32))|pb[pairs[:,1]].astype(np.uint64);pairs=pairs[af[pairs[:,0]]&~np.isin(key,K)]
   if not len(pairs):counts.append({'neighbor':k,'nearPairs':total,'guardPairs':0,'rows':0,'noPositiveAxis':0});continue
   a=P[self.F[pairs[:,0]]];b=Bv[FB[pairs[:,1]]];ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);axes=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);nn=np.linalg.norm(axes,axis=2);valid=nn>1e-13;axes/=np.maximum(nn[:,:,None],1e-13)
   ap=np.einsum('nvc,nkc->nvk',a,axes);bp=np.einsum('nvc,nkc->nvk',b,axes);gaps=np.where(np.c_[valid,valid],np.c_[bp.min(1)-ap.max(1),ap.min(1)-bp.max(1)],-np.inf);r=np.arange(len(a));ix=gaps.argmax(1);gap=gaps[r,ix];K0=axes.shape[1];direc=axes[r,ix%K0]*np.where(ix<K0,1.,-1.)[:,None];lower=np.einsum('nvc,nc->nv',b,direc).min(1)
   sel=np.flatnonzero(gap>1e-8);nr=0
   for i in sel:
    for v in self.F[pairs[i,0]]:
     if not vf[v]:continue
     slack=float(lower[i]-P[v]@direc[i]);assert slack>0
     if slack>np.sqrt(3)*trust+.02:continue
     cols=3*self.j[v,:,None]+np.arange(3);coeff=self.w[v,:,None]*direc[i]
     inequality(cols.ravel(),coeff.ravel(),slack-min(1e-5,.5*slack));nr+=1
   counts.append({'neighbor':k,'nearPairs':total,'guardPairs':int(len(sel)),'rows':nr,'noPositiveAxis':int(len(pairs)-len(sel))})
  return counts
nearGuard=NearGuard()
exec(compile(Path('research/20261231-1900/dense-near-addon1900.py').read_text().replace('middle-','deltpost-'),'dense-step-guard','exec'))
denseGuard=DenseStepGuard()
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
 return {'monoRows':nmono,'bonePointGuardRows':npoint,'denseBone':denseGuard.setup(YY[0],trust,inequality),'nearMixed':nearGuard.constraints(YY[0],trust,inequality),'adaptiveWitnessRows':adaptive.constraints(YY[0],trust,inequality)}
m.extraInequalities=extra
tm=load('tm','research/20261231-1030/tangent-step1030.py');s=Path('research/20261231-1030/tangent-step1030.py').read_text().replace(" A=coo_matrix((vu,(ru,cu))"," extra=m.extraInequalities(Y,trust,inequality,off)\n for c,x in m.charts.items():\n  for j in x.fixed:\n   for k in range(3):equality([3*int(j)+k],[1.])\n A=coo_matrix((vu,(ru,cu))").replace("'variables':N,","'variables':N,'extraGuard':extra,");
s=s.replace("N=3*int(m.offset[-1]);ru=[]","Nfull=3*int(m.offset[-1]);fullCols=np.asarray(m.localCols);mp=np.full(Nfull,-1,int);mp[fullCols]=np.arange(len(fullCols));N=len(fullCols);ru=[]")
s=s.replace("cols=np.asarray(cols,int).ravel();vals=np.asarray(vals,float).ravel();ok=np.abs(vals)>1e-15","cols=mp[np.asarray(cols,int).ravel()];vals=np.asarray(vals,float).ravel();ok=(np.abs(vals)>1e-15)&(cols>=0)\n  if not np.any(ok):return")
s=s.replace("c=m.flatten(G);scale=", "c=m.flatten(G)[fullCols];scale=")
s=s.replace("return d,meta","d0=np.zeros(Nfull);d0[fullCols]=d;return d0,meta")
exec(compile(s,'middle-local-tangent','exec'),tm.__dict__)
loc=tm.lp_direction
def local_direction(m,Y,G,guards,trust=.25,interior=.002):
 ch=m.charts[0];ai,bi,ss=ch.ia,ch.ib,ch.surf;norm=np.linalg.norm(G[0],axis=1);norm[fixed]=0
 candidates=np.flatnonzero(norm>1e-12);pick=candidates[np.argsort(-norm[candidates],kind='stable')[:80]];mask=np.zeros(len(norm),bool);mask[pick]=True
 near=(mask[ai]|mask[bi]).any(1);# add neighbors to selected incident tets only
 nb=np.unique(np.r_[ai[near].ravel(),bi[near].ravel()]);nb=nb[~np.isin(nb,fixed)];mask[nb]=True
 active=(mask[ai]|mask[bi]).any(1);ch.ia=ai[active];ch.ib=bi[active];ch.surf=ss[active];m.localCols=(np.flatnonzero(mask)[:,None]*3+np.arange(3)).ravel()
 try:
  d,q=loc(m,Y,G,guards,trust,interior);q.update(activeNodes=int(mask.sum()),activeTets=int(active.sum()));return d,q
 finally:ch.ia=ai;ch.ib=bi;ch.surf=ss
tm.lp_direction=local_direction

initial=metrics(Y);assert good(initial);hist=[{'iteration':0,**initial}];trust=float(os.environ.get("SCREEN_TRUST",".40"));print(tag,'init',initial['bad'],initial['newVsOld'],initial['fitRMSMm'],initial['loss'],flush=True)
for it in range(1,iters+1):
 q,G=metrics(Y,True);d,lp=tm.lp_direction(m,{0:Y},G,{},trust,.0005)
 if d is None:hist.append({'iteration':it,'alpha':0,'LP':lp,**q});trust*=.5;continue
 d=d.reshape(-1,3);alpha=1;ok=False;rejected=[]
 for _ in range(7):
  U=Y+alpha*d;U[fixed]=Y[fixed];v=metrics(U);v['denseStep']=denseGuard.check(U)
  if good(v)and not(v['denseStep']['bad']or v['denseStep']['unresolved'])and v['loss']<q['loss']-1e-7 and v['boneSeverity']<=q['boneSeverity']+1e-7 and v['rayFit']['loss']<=1e-7 and v['adaptive']['loss']<q['adaptive']['loss']-1e-10 and v['screen']['loss']<=initial['screen']['loss']*1.002 and v['fitRMSMm']<=initial['fitRMSMm']+.3 and v['coverage']['loss']<=initial['coverage']['loss']*1.002:ok=True;break
  rejected.append({'alpha':alpha,'materialBad':v['material']['badTets'],'monoBad':v['material']['monoBad'],'denseBad':v['denseStep']['bad'],'denseUnresolved':v['denseStep']['unresolved'],'newBone':v['newVsChart'],'screenLoss':v['screen']['loss'],'coverageLoss':v['coverage']['loss'],'rayLoss':v['rayFit']['loss']});alpha*=.5
 if ok:Y=U;trust=min(float(os.environ.get("SCREEN_MAX_TRUST",".45")),max(.012,trust*max(.5,min(1.3,alpha*2))))
 else:v=q;alpha=0;trust*=.5
 hist.append({'iteration':it,'alpha':alpha,'LP':lp,'rejectedTrials':rejected,**v});print(tag,it,'alpha',alpha,'bad',v['bad'],'newOld',v['newVsOld'],'sev',round(v['boneSeverity'],3),'adaptiveMax',round(v['adaptive']['maxExtraMm'],8),'adaptiveCount',v['adaptive']['nearTarget'],'screen',round(v['screen']['loss'],3),'coverage',round(v['coverage']['loss'],3),'fit',round(v['fitRMSMm'],3),'ray',round(v['rayFit']['rmsMm'],3),'mixed',round(v['contactProxyLoss'],3),'trust',round(trust,3),'sec',round(time.time()-ts),flush=True)
 if (ok and v['adaptive']['nearTarget']==0)or trust<.010 or time.time()-ts>float(os.environ.get("SCREEN_TIME_BUDGET","540")):break
q=metrics(Y);assert good(q)and np.array_equal(Y[fixed],z['field'][fixed]);p=(pos(Y)[:nraw]*S).astype('<f4');assert np.array_equal(p[C!=0],t.target[C!=0]);f=D/(tag+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=Y,referenceRotation=T,position=p,pinHumerus=ownerFixed,pinTrunk=np.empty(0,int))
out={'scope':__doc__,'initial':initial,'history':hist,'final':q,'fieldSHA':H(Y.tobytes()),'fileSHA':H(f.read_bytes()),'positionSHA':H(p.tobytes()),'seconds':time.time()-ts,'releaseReady':False};(D/(tag+'.json')).write_text(json.dumps(out,indent=2));print(tag,'DONE',q['bad'],q['newVsOld'],q['fitRMSMm'],flush=True)
denseGuard.close()
for b in B:b.mesh.close()
