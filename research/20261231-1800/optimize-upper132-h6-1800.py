"""Research local H6 chart at 132°, exact parent boundary and original
owner support frozen, source signed depth against all82 bones, all-plane
material and global reference monotonicity. Near-separated stock neighbor
pairs conservative axis guard; independent exact checks after optimization.
No anatomical owner reassignment, no release."""
from pathlib import Path
from types import SimpleNamespace
import numpy as np,json,sys,hashlib,time,re,gzip,importlib.util,subprocess,itertools
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import vtk_to_numpy
D=Path('../grid1400');G=Path('../grid1800');R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
nd=load('nd','research/20261231-1330/native-depth1330.py')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')]);g=SimpleNamespace(weights=weights,tetra_edges=tetra_edges,J=J)
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('def proj(')]);ar=SimpleNamespace(met=met)
seed=sys.argv[1] if len(sys.argv)>1 else 'upper132-local-h6-1800';iters=int(sys.argv[2]) if len(sys.argv)>2 else 16;tag=seed+'-bonecontact1800';z=np.load(G/(seed+'.npz'));P=D/(seed+'-part');q=json.load(open(P/'receipt.json'));lo,n,h=z['lo'],z['n'],float(z['step']);Y=z['field'].copy();T=z['referenceRotation'];fixed=z['fixed'];free=z['free'];N=len(Y);assert len(free)==23
def read(f,t,sha):
 b=f.read_bytes();assert H(b)==sha;return np.frombuffer(b,t).reshape(-1,3)
X=read(P/'trap-source-mm.bin','<f8',q['sourceMmSHA']);F=read(P/'trap-faces.bin','<u4',q['facesSHA']);base=read(P/'trap-decoded.bin','<f8',q['decodedSHA'])/S;pa=np.fromfile(P/'trap-parents.bin','<u4');assert H(pa.tobytes())==q['parentSHA']
loc=((X>=lo)&(X<=lo+(n-1)*h)).all(1);ids=np.flatnonzero(loc);J,W=weights(X[ids],lo,n,h);jAll=np.zeros((len(X),4),int);wAll=np.zeros((len(X),4));jAll[ids]=J;wAll[ids]=W;vfree=np.zeros(len(X),bool);vfree[ids]=(np.isin(J,free)&(W>1e-14)).any(1);af=vfree[F].any(1);Factive=F[af];assert np.all(loc[Factive]);print('active source vertices and faces',vfree.sum(),af.sum(),flush=True)
def full(U):
 out=base.copy();out[ids]=np.einsum('ij,ijk->ik',W,U[J]);return out
# Dense points include all local refined triangles, exact previous adverse
# witnesses, and raw source/edge/centroid samples lying in the local patch.
src=np.load(G/'upper132-local-h6-1800-source1800/source.npz');fine=F[src['levels']==6];E=np.unique(np.sort(fine[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);raw=np.fromfile(D/'trap/trap-rest-mm.f64','<f8').reshape(-1,3);rf=np.fromfile(D/'trap/trap-faces.u32','<u4').reshape(-1,3);re0=np.unique(np.sort(rf[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
rawDense=np.r_[raw,raw[re0].mean(1),raw[rf].mean(1)];locraw=((rawDense>=lo)&(rawDense<=lo+(n-1)*h)).all(1);rawDense=rawDense[locraw]
X0=np.unique(np.r_[X[np.unique(fine)],X[E].mean(1),X[fine].mean(1),rawDense],axis=0);assert (((X0>=lo)&(X0<=lo+(n-1)*h)).all(1)).all();jj,ww=weights(X0,lo,n,h)
print('dense local samples',len(X0),flush=True)
def pos(U):return np.einsum('ij,ijk->ik',ww,U[jj])
P0=pos(Y);ia,ib=g.tetra_edges(n);rig=next(x['meta']['bones']for x in json.load(open(R/'receipt.json'))['poses']if x['angle']==132)
# pinned original atlas bone reads
atlas=json.load(open('research/20261231-0330/atlas-receipt0330.json'));idx={r['id']:r for r in atlas['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({x['id']:x['file']for x in mm});assert len(bones)==82
def scatter(j,w,v):
 x=(w[:,:,None]*v[:,None,:]).reshape(-1,3);return np.stack([np.bincount(j.ravel(),weights=x[:,k],minlength=N)for k in range(3)],1)
class Bone:
 def __init__(self,b,fn):
  self.b=b;p=Path('/tmp/atlas0530')/fn;assert H(p.read_bytes())==idx[fn[:-4]]['sha256'];r=vtk.vtkSTLReader();r.SetFileName(str(p));r.Update();a=r.GetOutput();v=vtk_to_numpy(a.GetPoints().GetData()).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];f=vtk_to_numpy(a.GetPolys().GetData()).reshape(-1,4)[:,1:].astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(a);self.V=v;self.F=f;self.rot=Rotation.from_quat(rig[b]['q'])if b in rig else Rotation.identity();self.p=np.array(rig[b]['p'])/S if b in rig else np.zeros(3);self.rest=np.array(rig[b]['rest'])/S if b in rig else np.zeros(3)
  Q=self.back(P0);low,high=v.min(0),v.max(0);self.ids=np.flatnonzero(((Q>=low-8)&(Q<=high+8)).all(1));self.valid=bool(len(self.ids))
  if self.valid:
   self.mesh=nd.Mesh(v,f);self.reserve=np.maximum(-self.query(X0[self.ids])[0],0);self.init=np.maximum(-self.query(Q[self.ids])[0],0)-self.reserve
 def back(self,v):return self.rot.inv().apply(v-self.p)+self.rest
 def query(self,Q):
  d,f,bc,flag,_=self.mesh.query(Q,threads=2);assert not np.any((flag!=0)&(np.abs(d)>.001));return d,f,bc,flag
 def get(self,P,grad=False):
  Q=self.back(P[self.ids]);d,f,bc,flag=self.query(Q);dep=np.maximum(-d,0)-self.reserve
  ex=np.maximum(dep-.095,0);new=np.maximum(dep-np.maximum(self.init,.1),0);val=float(ex@ex+.2*ex.sum()+4*new@new)
  r=dict(bone=self.b,bad=int((dep>.1).sum()),new=int(((dep>.1)&(self.init<=.1)).sum()),severity=float(np.maximum(dep-.1,0)@np.maximum(dep-.1,0)),maxExtraMm=float(dep.max(initial=0)),loss=val)
  if not grad:return r
  sel=np.flatnonzero((ex+new)>0);near=np.einsum('ij,ijk->ik',bc[sel],self.V[self.F[f[sel]]]);dd=Q[sel]-near;dr=self.rot.apply(dd/np.maximum(np.linalg.norm(dd,axis=1)[:,None],1e-15)*np.sign(d[sel,None]));gg=-(2*ex[sel]+.2*(ex[sel]>0)+8*new[sel])[:,None]*dr;self.last=(Q,d,f,bc,flag)
  return r,scatter(jj[self.ids[sel]],ww[self.ids[sel]],gg)
B=[Bone(b,fn)for b,fn in bones.items()];B=[b for b in B if b.valid];print('bone near',[(b.b,len(b.ids),int((b.init>.1).sum()))for b in B],flush=True)
# exact baseline ledgers and conservative near-separation on active patch
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==132);NB=[]
for rec in sr['source']:
 k=rec['id']; 
 if k=='v59TrapUpper':continue
 led=json.load(gzip.open(D/(seed+'-'+k+'-ledger.json.gz')));assert led['unresolved']==0 and led['positionASHA']==q['decodedSHA']and led['faceASHA']==q['facesSHA']
 bpath=R/pose['files'][k]['name'];fpath=R/'reference'/rec['files']['faces']['name'];bb=read(bpath,'<f4',led['positionBSHA']).astype(float)/S;bf=read(fpath,'<u4',led['faceBSHA']);K=np.array([(r['parentA']<<32)|r['parentB']for r in led['witnesses']],np.uint64)
 pp=np.fromfile(D/(seed+'-'+k+'-pairs.u32'),'<u4').reshape(-1,2);key=(pa[pp[:,0]].astype(np.uint64)<<np.uint64(32))|pp[:,1].astype(np.uint64);pp=pp[af[pp[:,0]]&np.isin(key,K)]
 NB.append((k,bpath,fpath,bb,bf,K,pp))
print('active exact contact children',[(k,len(pp))for k,_,_,_,_,_,pp in NB],flush=True)
def axes_data(a,b):
 ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);nn=np.linalg.norm(ax,axis=2);valid=nn>1e-13;ax/=np.maximum(nn[:,:,None],1e-13);ap=np.einsum('nvc,nkc->nvk',a,ax);bp=np.einsum('nvc,nkc->nvk',b,ax)
 return ax,valid,ap,bp
def contact(U,grad=False):
 P=full(U);loss=0.;GG=np.zeros((len(P),3));rows=[]
 for k,_,_,bb,bf,K,pp in NB:
  if not len(pp):continue
  fi=F[pp[:,0]];a=P[fi];b=bb[bf[pp[:,1]]];ax,valid,ap,bp=axes_data(a,b);v=np.where(np.c_[valid,valid],np.c_[ap.max(1)-bp.min(1),bp.max(1)-ap.min(1)],np.inf);r=np.arange(len(a));i=v.argmin(1);d=v[r,i];dep=np.maximum(d+.12,0);w=1000./len(pp);lv=float(w*dep@dep);loss+=lv;rows.append(dict(neighbor=k,pairs=len(pp),proxyOverlap=int((d>0).sum()),loss=lv))
  if grad:
   K0=ax.shape[1];direction=ax[r,i%K0]*np.where(i<K0,1.,-1.)[:,None];j=np.where(i<K0,np.argmax(ap[r,:,i%K0],axis=1),np.argmin(ap[r,:,i%K0],axis=1));np.add.at(GG,fi[r,j],2*w*dep[:,None]*direction)
 return (loss,rows,scatter(J,W,GG[ids]))if grad else(loss,rows)
ch=SimpleNamespace(ia=ia,ib=ib,surf=np.ones(len(ia),bool),V=np.zeros((0,0)),support=np.empty(0,int),fixed=fixed);m=SimpleNamespace(g=g,h=h,charts={0:ch},offset=np.array([0,N]),flatten=lambda V:V[0].ravel())
outpath=G/(tag+'-near-dynamic.f64');pairpath=G/(tag+'-near-dynamic.u32')
def near_constraints(U,trust,inequality):
 P=full(U);(P*S).astype('<f8').tofile(outpath);rows=[]
 for k,bpath,fpath,bb,bf,K,_ in NB:
  out=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(outpath),str(Ppath/'trap-faces.bin'),str(bpath),str(fpath),str(pairpath),str(trust*S+1e-10)],text=True));pairs=np.fromfile(pairpath,'<u4').reshape(-1,2);assert len(pairs)==out['exactCandidates']
  key=(pa[pairs[:,0]].astype(np.uint64)<<np.uint64(32))|pairs[:,1].astype(np.uint64);pairs=pairs[af[pairs[:,0]]&~np.isin(key,K)]
  if not len(pairs):continue
  a=P[F[pairs[:,0]]];b=bb[bf[pairs[:,1]]];ax,valid,ap,bp=axes_data(a,b);gs=np.where(np.c_[valid,valid],np.c_[bp.min(1)-ap.max(1),ap.min(1)-bp.max(1)],-np.inf);r=np.arange(len(a));ix=gs.argmax(1);gap=gs[r,ix];K0=ax.shape[1];direc=ax[r,ix%K0]*np.where(ix<K0,1.,-1.)[:,None];lower=np.einsum('nvc,nc->nv',b,direc).min(1);sel=np.flatnonzero(gap>1e-8);nr=0
  for i in sel:
   for v in F[pairs[i,0]]:
    if not vfree[v]:continue
    slack=float(lower[i]-P[v]@direc[i]);assert slack>0
    if slack>np.sqrt(3)*trust+.02:continue
    cols=3*jAll[v,:,None]+np.arange(3);coeff=wAll[v,:,None]*direc[i];inequality(cols.ravel(),coeff.ravel(),slack-min(1e-5,.5*slack));nr+=1
  rows.append(dict(neighbor=k,nearPairs=len(pairs),rows=nr,noPositiveAxis=int(len(pairs)-len(sel))))
 return rows
Ppath=P
def extra(YY,trust,inequality,off):
 U=YY[0];A=T.T@g.J(U,ia,ib,h);ev,V=np.linalg.eigh((A+A.transpose(0,2,1))*.5);nm=0;np0=0
 for i,j in zip(*np.where(ev<.04+6*trust/h)):
  e=V[i,:,j];gg=-(T@np.outer(e,e)).T/h;aa=3*ia[i,:,None]+np.arange(3);bb=3*ib[i,:,None]+np.arange(3);inequality(np.r_[aa.ravel(),bb.ravel()],np.r_[-gg.ravel(),gg.ravel()],float(ev[i,j]-.014));nm+=1
 for b in B:
  Q,d,f,bc,flag=b.last;slack=d+b.reserve+.1;sel=np.flatnonzero((b.init<=.1)&(slack<np.sqrt(3)*trust+.03)&(flag==0)&(np.abs(d)>1e-8))
  if not len(sel):continue
  si=b.ids[sel];freeSample=(np.isin(jj[si],free)&(ww[si]>1e-14)).any(1);sel=sel[freeSample];si=b.ids[sel]
  near=np.einsum('ij,ijk->ik',bc[sel],b.V[b.F[f[sel]]]);x=Q[sel]-near;Gd=b.rot.apply(x/np.maximum(np.linalg.norm(x,axis=1)[:,None],1e-15)*np.sign(d[sel,None]))
  for i,j,k in zip(si,sel,Gd):
   c=3*jj[i,:,None]+np.arange(3);v=-ww[i,:,None]*k;inequality(c.ravel(),v.ravel(),max(0.,float(slack[j])-.0002));np0+=1
 return dict(monoRows=nm,boneRows=np0,nearMixed=near_constraints(U,trust,inequality))
m.extraInequalities=extra
tm=load('tm','research/20261231-1030/tangent-step1030.py')
s=Path('research/20261231-1030/tangent-step1030.py').read_text().replace(" A=coo_matrix((vu,(ru,cu))"," extra=m.extraInequalities(Y,trust,inequality,off)\n for c,x in m.charts.items():\n  for j in x.fixed:\n   for k in range(3):equality([3*int(j)+k],[1.])\n A=coo_matrix((vu,(ru,cu))").replace("'variables':N,","'variables':N,'extraGuard':extra,")
exec(compile(s,'local-tangent','exec'),tm.__dict__)
def metrics(U,grad=False):
 Z=pos(U);diff=U-z['base'];fit=float(np.sum(diff*diff));J0=g.J(U,ia,ib,h);a=ar.met(J0);J1=T.T@J0;v=np.linalg.eigvalsh((J1+J1.transpose(0,2,1))*.5)[:,0];rows=[];GG=np.zeros_like(U)
 for b in B:
  if grad:r,Gd=b.get(Z,True);GG+=Gd
  else:r=b.get(Z)
  rows.append(r)
 if grad:cl,cr,cg=contact(U,True)
 else:cl,cr=contact(U)
 # bone-first, with contact non-worsening as separate acceptance.
 loss=35*sum(r['loss']for r in rows)+2*cl+.15*fit
 out=dict(material={**a,'monoMin':float(v.min()),'monoBad':int((v<.012).sum())},boneRows=rows,bad=sum(r['bad']for r in rows),new=sum(r['new']for r in rows),severity=sum(r['severity']for r in rows),contactLoss=cl,contactRows=cr,maxNodeMoveMm=float(np.linalg.norm(diff,axis=1).max()),loss=loss)
 if grad:
  GG=35*GG+2*cg+.3*diff;GG[fixed]=0;return out,{0:GG}
 return out
def good(q):return not(q['material']['badTets']or q['material']['monoBad']or q['new'])
q0=metrics(Y);assert good(q0);hist=[dict(it=0,**q0)];trust=.15;print('init',q0['bad'],q0['severity'],q0['contactLoss'],flush=True)
for it in range(1,iters+1):
 q,grad=metrics(Y,True);d,lp=tm.lp_direction(m,{0:Y},grad,{},trust,.0005)
 if d is None:hist.append(dict(it=it,alpha=0,LP=lp,**q));trust*=.5;print('no descent',it,trust,flush=True);continue
 d=d.reshape(-1,3);alpha=1.;ok=False
 for _ in range(8):
  U=Y+alpha*d;U[fixed]=Y[fixed];v=metrics(U)
  if good(v)and v['loss']<q['loss']-1e-8 and v['severity']<=q['severity']+1e-8 and v['contactLoss']<=q['contactLoss']+1e-7:ok=True;break
  alpha*=.5
 if ok:Y=U;trust=min(.25,max(.005,trust*max(.5,min(1.2,alpha*2))))
 else:v=q;alpha=0;trust*=.5
 hist.append(dict(it=it,alpha=alpha,LP=lp,**v));print('iter',it,'alpha',alpha,'bad',v['bad'],'severity',round(v['severity'],4),'mixed',round(v['contactLoss'],4),'trust',round(trust,4),'sec',round(time.time()-ts),flush=True)
 if trust<.005 or time.time()-ts>300 or v['bad']==0:break
q=metrics(Y);assert good(q)and np.array_equal(Y[fixed],z['field'][fixed]);np.savez_compressed(G/(tag+'.npz'),lo=lo,n=n,step=h,field=Y,base=z['base'],fixed=fixed,free=free,referenceRotation=T,ownerIds=z['ownerIds']);rec=dict(scope=__doc__,seed=seed,tag=tag,initial=q0,history=hist,final=q,fieldSHA=H(Y.tobytes()),seconds=time.time()-ts,releaseReady=False);(G/(tag+'.json')).write_text(json.dumps(rec,indent=2));print('DONE',q['bad'],q['severity'],q['contactLoss'],flush=True)
for b in B:b.mesh.close()
