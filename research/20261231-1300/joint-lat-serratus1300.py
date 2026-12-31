"""Paired independent material-chart coupling at measured90. Exact
source-separated LAT/native serratus child witnesses create a dynamic
separation objective; each chart retains its own source/owner/guard and
material/monotonic criteria. Original LAT mathematical fields and
serratus source chart are only numerical initializers, never accepted
whole body. No new serratus attachment model or changed proxy owners."""
from pathlib import Path
import numpy as np,json,gzip,time,sys,importlib.util,os,hashlib
from types import SimpleNamespace
from scipy.sparse import coo_matrix,kron,eye,block_diag
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat','research/20261231-1000/component-material1000.py');p=mat.p;g=p.g;origgrp=g.grp.copy();g.grp=np.zeros_like(g.grp)
sg=load('sg','research/20261231-1030/sliding-coupled-patch1030.py');cg=load('coverage','research/20261231-1230/residual-free-guide1230.py');O=Path('../grid1300');L=Path('../grid1200');P=O/'serratus';H=lambda b:hashlib.sha256(b).hexdigest()
mode=sys.argv[1];itmax=int(sys.argv[2]);label=f'joint-native-serratus-{mode}-h12';h=12.;ts=time.time()
latLabel=f'commoncoarsecover-{mode}-h12-p000-w5';serLabel='serratus-canonical-chart-h12';initial=[(L,latLabel),(O,serLabel)]
Z=[]
for root,k in initial:
 f=root/(k+'.npz');z=np.load(f);mt=json.load(open(root/(k+'-exact-material.json')));mo=json.load(open(root/(k+'-exact-monotone.json')));assert mt['allPassed']and mo['allPassed']and H(f.read_bytes())==mt['fileSHA']==mo['fileSHA'] and H(z['field'].tobytes())==mt['fieldSHA']==mo['fieldSHA'];Z.append(z)
class Chart:
 def __init__(self,z,c):
  self.c=c;self.h=h;self.lo=z['lo'];self.n=z['n'];self.node=(np.indices(tuple(self.n)).reshape(3,-1).T*h+self.lo);self.N=len(self.node);self.Y=z['field'].copy();self.ia0,self.ib0=g.tetra_edges(self.n);self.active=np.tile(z['retained'].ravel(),6);self.surf=np.tile(z['boundary'].ravel(),6)[self.active];self.ia,self.ib=self.ia0[self.active],self.ib0[self.active];self.T=z['referenceRotation'].T;self.fixed=np.empty(0,int)
  if c==0:
   lo,n,node,ix,self.pin,self.po,self.support,self.V,self.d,info=p.constraint(0,mode,h,(0,0,0),90);assert np.array_equal(lo,self.lo)and np.array_equal(n,self.n)and info['targetResidualMm']<5e-8
  else:
   self.fixed=z['staticNodes'];self.support=np.empty(0,int);self.V=np.zeros((0,0));self.d=np.zeros((0,3));assert np.array_equal(self.Y[self.fixed],self.node[self.fixed])
 def project(self,Y):
  a=Y.copy()
  if len(self.support):a[self.support]+=self.V.T@(self.d-self.V@a[self.support])
  if len(self.fixed):a[self.fixed]=self.node[self.fixed]
  return a
 def gradproject(self,G):
  a=G.copy()
  if len(self.support):a[self.support]-=self.V.T@(self.V@a[self.support])
  if len(self.fixed):a[self.fixed]=0
  return a
 def scatter(self,j,w,gg):
  v=(w[:,:,None]*gg[:,None,:]).reshape(-1,3);return np.stack([np.bincount(j.ravel(),weights=v[:,k],minlength=self.N)for k in range(3)],1)
 def metric(self,Y):
  A=g.J(Y,self.ia0,self.ib0,h);B=self.T@A;v=np.linalg.eigvalsh(.5*(B+B.transpose(0,2,1)))[:,0];r=mat.metrics(A[self.active],self.surf);r.update(monoMin=float(v.min()),monoBad=int((v<.012).sum()));return r
 def basis(self):
  nc=np.ceil((self.n-1)/2).astype(int)+1;j,w=g.weights(self.node,self.lo,nc,2*h);return kron(coo_matrix((w.ravel(),(np.repeat(np.arange(self.N),4),j.ravel())),shape=(self.N,int(np.prod(nc)))).tocsr(),eye(3),format='csr')
ch={i:Chart(z,i)for i,z in enumerate(Z)};offset=np.r_[0,np.cumsum([a.N for a in ch.values()])];m=SimpleNamespace(g=g,h=h,charts=ch,offset=offset,flatten=lambda Y:np.concatenate([Y[i].ravel()for i in ch]));m.coarseBasis=block_diag([a.basis()for a in ch.values()],format='csr')
guards={}
if mode=='slide':
 os.environ['SLIDE_RESERVE_TIGHTEN']='.005';gp=SimpleNamespace(**{k:getattr(g,k)for k in ['X','ids','owners','H','S','weights','transform','rigs']},grp=origgrp);sub=[sg.Guard(SimpleNamespace(g=gp,h=h,mode=mode),c,ch[0],20 if c==7 else 40)for c in [7,8]]
 class GuardBoth:
  def __init__(self):
   self.pj=np.concatenate([x.pj for x in sub]);self.pw=np.concatenate([x.pw for x in sub]);self.target=np.concatenate([x.target for x in sub]);self.signedTarget=np.concatenate([x.signedTarget for x in sub]);self.fullDi=sub[0].fullDi
  def sliding(self,Y):
   a=[x.sliding(Y)for x in sub];return tuple(np.concatenate([x[i]for x in a])for i in range(4))
  def measure(self,Y):
   a=[x.measure(Y)for x in sub];return {'patchGapCount':sum(x['patchGapCount']for x in a),'signedDepthCount':sum(x['signedDepthCount']for x in a),'maxPatchDistanceMm':max(x['maxPatchDistanceMm']for x in a),'maxAddedDepthMm':max(x['maxAddedDepthMm']for x in a)}
 guards[0]=GuardBoth()
# All broad child pairs tied to exact source-separated contact parent pairs,
# not only first representative. Source-existing contact excluded.
LP=L/(latLabel+'-part');SP=O/(serLabel+'-part');rl=json.load(open(LP/'receipt.json'));rs=json.load(open(SP/'receipt.json'))
def shape(root,kind,q):
 X=np.fromfile(root/f'{kind}-source-mm.bin','<f8').reshape(-1,3);F=np.fromfile(root/f'{kind}-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(root/f'{kind}-parents.bin','<u4');assert H(X.tobytes())==q['sourceMmSHA'] and H(F.tobytes())==q['facesSHA']and H(pa.tobytes())==q['parentSHA'];return X,F,pa
Xa,Fa,Pa=shape(LP,mode,rl);Xb,Fb,Pb=shape(SP,'serratus',rs)
led=json.load(gzip.open(O/(serLabel+'-LAT-'+mode+'-ledger.json.gz')));assert led['positionASHA']==rl['decodedSHA']and led['positionBSHA']==rs['decodedSHA']and led['unresolved']==0
key=lambda a,b:(a.astype(np.uint64)<<np.uint64(32))|b.astype(np.uint64)
K=np.array([(int(a['parentA'])<<32)|int(a['parentB'])for a in led['witnesses']],np.uint64);pairs=np.fromfile(O/(serLabel+'-LAT-'+mode+'-broad.u32'),'<u4').reshape(-1,2);pairs=pairs[np.isin(key(Pa[pairs[:,0]],Pb[pairs[:,1]]),K)];assert len(pairs)>=led['newSourceSeparatedChildPairs']
class Contact:
 def __init__(self,pairs):
  self.n=len(pairs);self.maps={}
  for c,X,F,ids in [(0,Xa,Fa,pairs[:,0]),(1,Xb,Fb,pairs[:,1])]:
   v,inv=np.unique(F[ids].ravel(),return_inverse=True);j,w=g.weights(X[v],ch[c].lo,ch[c].n,h);self.maps[c]=(inv.reshape(-1,3),j,w)
 def metric(self,Y,gradient=False):
  P={};A={}
  for c,(v,j,w) in self.maps.items():P[c]=np.einsum('ij,ijk->ik',w,Y[c][j]);A[c]=P[c][v]
  a,b=A[0],A[1];ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);n=np.linalg.norm(ax,axis=2);valid=n>1e-11;ax/=np.maximum(n[:,:,None],1e-11)
  ap=np.einsum('nvc,nkc->nvk',a,ax);bp=np.einsum('nvc,nkc->nvk',b,ax);v=np.where(np.c_[valid,valid],np.c_[ap.max(1)-bp.min(1),bp.max(1)-ap.min(1)],np.inf);ii=v.argmin(1);r=np.arange(len(ii));d=v[r,ii];K=ax.shape[1];dep=np.maximum(d+.35,0);weight=2000./self.n;loss=float(weight*np.dot(dep,dep));q={'witnessChildren':self.n,'proxyOverlaps':int((d>0).sum()),'proxyMarginViolations':int((dep>0).sum()),'proxyLoss':loss,'maxProxyPushMm':float(d.max())}
  if not gradient:return q
  direction=ax[r,ii%K]*np.where(ii<K,1.,-1.)[:,None];i0=np.where(ii<K,np.argmax(ap[r,:,ii%K],axis=1),np.argmin(ap[r,:,ii%K],axis=1));i1=np.where(ii<K,np.argmin(bp[r,:,ii%K],axis=1),np.argmax(bp[r,:,ii%K],axis=1));GG={}
  for c,sel,sign in [(0,i0,1),(1,i1,-1)]:
   v,j,w=self.maps[c];ix=v[r,sel];gg=sign*2*weight*dep[:,None]*direction;v0=np.stack([np.bincount(ix,weights=gg[:,k],minlength=len(P[c]))for k in range(3)],1);GG[c]=ch[c].scatter(j,w,v0)
  return q,GG
ct=Contact(pairs);coverage=cg.Coverage(g,ch[0],mode)
# Preserve a soft original source-shaped contour guide for serratus; not an
# attachment claim. Normalize area weights and include all moving vertices.
sx=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3);sf=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);sd=np.fromfile(P/'guideWorld.bin','<f8').reshape(-1,3)/g.S;proxy=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);sd[proxy]=sx[proxy];area=np.linalg.norm(np.cross(sx[sf[:,1]]-sx[sf[:,0]],sx[sf[:,2]]-sx[sf[:,0]]),axis=1)/2;sw=np.bincount(sf.ravel(),weights=np.repeat(area/3,3),minlength=len(sx));sw*=1200/sw.sum();sj,ww=g.weights(sx,ch[1].lo,ch[1].n,h)
def serguide(Y,grad=False):
  S=np.einsum('ij,ijk->ik',ww,Y[sj]);d=S-sd;loss=float(np.sum(sw[:,None]*d*d));return (loss,ch[1].scatter(sj,ww,2*sw[:,None]*d))if grad else loss
# Measure actual bone depth witness proxy for each chart at initial shape;
# signed surface directions refreshed for source-index known points.
import re,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={x['id']:x for x in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});rig=g.rigs[90]
class BoneWitness:
 def __init__(self,c,X,Y):
  self.c=c;self.rows=[];self.j,self.w=g.weights(X,ch[c].lo,ch[c].n,h);P=np.einsum('ij,ijk->ik',self.w,Y[self.j])
  for k,fn in bones.items():
   path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==idx[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(path));r.Update();poly=vtk.vtkPolyData();poly.DeepCopy(r.GetOutput());v=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/g.S+v[:,2]-1341,v[:,1]+72+.08/g.S];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));poly.SetPoints(pts);assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(poly);di=vtk.vtkImplicitPolyDataDistance();di.SetInput(poly)
   rot=Rotation.from_quat(rig[k]['q'])if k in rig else Rotation.identity();p=np.array(rig[k]['p'])/g.S if k in rig else np.zeros(3);rest=np.array(rig[k]['rest'])/g.S if k in rig else np.zeros(3)
   x=rot.inv().apply(P-p)+rest;sel=np.flatnonzero(np.all((x>=v.min(0)-1)&(x<=v.max(0)+1),axis=1)); 
   if not len(sel):continue
   a=self.signed(di,X[sel]);b=self.signed(di,x[sel]);target=-np.maximum(-a,0)-.1;keep=b<target+.7
   if keep.any():self.rows.append((k,di,rot,p,rest,sel[keep],target[keep]))
  print('known bone witnesses',c,sum(len(x[5])for x in self.rows),flush=True)
 @staticmethod
 def signed(di,x):
  a=vtk.vtkDoubleArray();a.SetNumberOfTuples(len(x));di.EvaluateFunction(numpy_to_vtk(np.ascontiguousarray(x),deep=False),a);return vtk_to_numpy(a).copy()
 def metric(self,Y,grad=False):
  P=np.einsum('ij,ijk->ik',self.w,Y[self.j]);loss=0.;ct=0;gg=np.zeros_like(P)
  for k,di,rot,p,rest,sel,target in self.rows:
   x=rot.inv().apply(P[sel]-p)+rest;d=self.signed(di,x);dep=np.maximum(target-d,0);ct+=int((dep>0).sum());loss+=float(dep@dep)
   if grad:
    i=np.flatnonzero(dep>0);v=np.zeros((len(i),3))
    for j,k in enumerate(i):q=[0.,0.,0.];di.EvaluateGradient(x[k],q);v[j]=q
    gg[sel[i]]+=-2*dep[i,None]*rot.apply(v)
  return (loss,ct,ch[self.c].scatter(self.j,self.w,gg))if grad else (loss,ct)
bone={0:BoneWitness(0,g.X,Z[0]['field']),1:BoneWitness(1,sx,Z[1]['field'])}
def met(Y,grad=False):
 r={i:ch[i].metric(Y[i])for i in ch};guard=guards[0].measure(Y[0])if guards else{'patchGapCount':0,'signedDepthCount':0}
 if grad:
  c,GG=ct.metric(Y,True);v,g0=coverage.metric(Y[0],True);s,g1=serguide(Y[1],True);b0=bone[0].metric(Y[0],True);b1=bone[1].metric(Y[1],True);G={0:ch[0].gradproject(GG[0]*8+g0*4+b0[2]*8),1:ch[1].gradproject(GG[1]*8+g1*.6+b1[2]*8)}
 else:c=ct.metric(Y);v=coverage.metric(Y[0]);s=serguide(Y[1]);b0=bone[0].metric(Y[0]);b1=bone[1].metric(Y[1])
 loss=8*c['proxyLoss']+4*v['coverageLoss']+.6*s+8*(b0[0]+b1[0]);out={'material':r,'guard':guard,'contact':c,'coverage':v,'serratusGuideLoss':s,'knownBoneLoss':[b0[0],b1[0]],'knownBoneCounts':[b0[1],b1[1]],'loss':loss}
 return (out,G)if grad else out
def good(q):return all(not a['badTets']and not a['monoBad']for a in q['material'].values())and not(q['guard']['patchGapCount']or q['guard']['signedDepthCount'])
def extra(Y,trust,inequality,off):
 n0=0
 for c,x in ch.items():
  J=g.J(Y[c],x.ia0,x.ib0,h);A=x.T@J;ev,V=np.linalg.eigh(.5*(A+A.transpose(0,2,1)))
  for i,j in zip(*np.where(ev<.04+6*trust/h)):
   e=V[i,:,j];grad=x.T.T@np.outer(e,e);gg=-grad.T/h;aa=3*(x.ia0[i,:,None]+off[c])+np.arange(3);bb=3*(x.ib0[i,:,None]+off[c])+np.arange(3);inequality(np.r_[aa.ravel(),bb.ravel()],np.r_[-gg.ravel(),gg.ravel()],float(ev[i,j]-.014));n0+=1
 return {'ambientMonoRows':n0}
m.extraInequalities=extra
tm=load('tm','research/20261231-1030/tangent-step1030.py');s=Path('research/20261231-1030/tangent-step1030.py').read_text()
s=s.replace(' A=coo_matrix((vu,(ru,cu))',' extra=m.extraInequalities(Y,trust,inequality,off)\n for c,x in m.charts.items():\n  for j in x.fixed:\n   for k in range(3):equality([3*(int(j)+off[c])+k],[1.])\n A=coo_matrix((vu,(ru,cu))')
s=s.replace(' c=m.flatten(G);',' B=m.coarseBasis;A=A@B;E=E@B; c=B.T@m.flatten(G);').replace("'variables':N","'variables':len(c),'fineVariables':N,'monotoneGuard':extra").replace('return d,meta','return np.asarray(B@d),meta')
exec(compile(s,'joint-separate-tangent','exec'),tm.__dict__)
Y={c:x.project(x.Y)for c,x in ch.items()};base=met(Y);assert good(base),base;hist=[{'iteration':0,**base}];trust=.8;print(label,'init',base,flush=True)
for it in range(1,itmax+1):
 old,G=met(Y,True);delta,lp=tm.lp_direction(m,Y,G,guards,trust=trust,interior=.001)
 if delta is None:
  hist.append({'iteration':it,'LP':lp,'alpha':0,**old});trust*=.5
  if trust<.02:break
  continue
 alpha=1;ok=False
 for _ in range(12):
  z={i:x.project(Y[i]+alpha*delta[3*offset[i]:3*offset[i+1]].reshape(x.N,3))for i,x in ch.items()};q=met(z)
  if good(q)and q['loss']<old['loss']-1e-7:ok=True;break
  alpha*=.5
 if ok:Y=z;trust=min(1.5,max(.025,trust*max(.45,min(1.2,2*alpha))))
 else:q=old;alpha=0;trust*=.5
 hist.append({'iteration':it,'LP':lp,'alpha':alpha,**q});print(label,it,'alpha',alpha,'contact',q['contact']['proxyOverlaps'],round(q['contact']['proxyLoss'],2),'bone',q['knownBoneCounts'],'coverage',round(q['coverage']['coverageProjectionRMSmm'],3),'sec',round(time.time()-ts),flush=True)
 if time.time()-ts>300 or trust<.02:break
end=met(Y);assert good(end);out={'scope':__doc__,'mode':mode,'initial':base,'final':end,'history':hist,'seconds':time.time()-ts,'fields':[],'releaseReady':False}
for i,root in enumerate([L,O]):
 z=Z[i];orig=initial[i][1];b={k:z[k]for k in z.files};b['field']=Y[i]
 if i==0:
  j,w=g.weights(g.X,ch[i].lo,ch[i].n,h);pos=(np.einsum('ij,ijk->ik',w,Y[i][j])*g.S).astype('<f4');assert np.array_equal(pos[ch[i].pin],z['position'][ch[i].pin]);k=label+'-lat'
 else:
  j,w=g.weights(np.fromfile(P/'sourceWorld.bin','<f8').reshape(-1,3)/g.S,ch[i].lo,ch[i].n,h);pos=(np.einsum('ij,ijk->ik',w,Y[i][j])*g.S).astype('<f4');assert np.array_equal(Y[i][ch[i].fixed],ch[i].node[ch[i].fixed]);pos[proxy]=z['position'][proxy];k=label+'-serratus'
 b['position']=pos;f=root/(k+'.npz');np.savez_compressed(f,**b);record={'scope':__doc__,'mode':mode if i==0 else 'serratus','fieldSHA':H(Y[i].tobytes()),'fileSHA':H(f.read_bytes()),'positionSHA':H(pos.tobytes()),'guardedProximityPass':not(end['guard']['patchGapCount']or end['guard']['signedDepthCount']),'releaseReady':False};(root/(k+'.json')).write_text(json.dumps(record,indent=2));out['fields'].append({'label':k,**record})
(O/(label+'.json')).write_text(json.dumps(out,indent=2));print(label,'DONE',end,flush=True)
