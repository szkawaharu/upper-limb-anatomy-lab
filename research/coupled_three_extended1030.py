"""Three source muscles jointly: full original posterior deltoid, ISP/TMin.
All positive-measure components get two conforming materials. Exact source proxy pins;
source sheets without valid material explicitly kept skinning-driven separate from anatomy.
Incremental near-contact/bone AL, exact fixed stock neighbor supports, explicit source shape barrier and determinant-certified numerical steps; static numerical homotopy only."""
from pathlib import Path as P
import numpy as np,json,hashlib,gzip,zipfile,io,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation,Slerp
from scipy.optimize import minimize
R=P('research');OUT=P('test-results/v077-extended-support-1030');OUT.mkdir(parents=True,exist_ok=True)
src=(R/'stock_contact_fixed0800.py').read_text();exec(compile(src[:src.index('B={}')],'exact body inputs','exec'))
# Previous source pairs are from exact original surfaces. Keep source geometry/masks untouched.
archive=b''.join((R/k['name']).read_bytes()for k in meta['parts']);assert H(archive)==meta['sha256'];Z=zipfile.ZipFile(io.BytesIO(archive))
root=P('/tmp/infra0800');root=next(x.parent for x in root.rglob('receipt.json'));ir=json.load(open(root/'receipt.json'));assert all(r['boundaryExact'] for r in ir['rows'])
q=np.load(root/'source.npz');Vinfra=q['positionsMm'];Finfra=q['faces'].astype(int)
m=json.load(open(R/'cuff-0730/minor-rest-manifest.json'));raw=gzip.decompress((R/'cuff-0730/minor-source-rest.f64.gz').read_bytes());assert H(raw)==m['rawSHA'];Vminor=np.frombuffer(raw,'<f8').reshape(-1,3).copy()
assert np.array_equal(Finfra,np.frombuffer(cdata('infraspinatus-faces.u32'),'<u4').reshape(-1,3))

postroot=P('/tmp/post0830/tetra');postroot=next(p.parent for p in postroot.rglob('receipt.json'))
maproot=P('/tmp/post0830/map');maproot=next(p.parent for p in maproot.rglob('receipt.json'))
postrec=json.load(open(postroot/'receipt.json'));maprec=json.load(open(maproot/'receipt.json'))
ps=np.load(maproot/'posterior-full-source.npz');pt=np.load(postroot/'original-source.npz')
Vpost=ps['positionsMm'];Fpost=ps['faces'].astype(int);assert np.array_equal(Vpost,pt['positionsMm']) and np.array_equal(Fpost,pt['faces'])
names=['teresMinor','infraspinatus','posteriorDeltoid'];Vv=[Vminor,Vinfra,Vpost];Ff=[F,Finfra,Fpost];data=[]
for name,V0,F0 in zip(names,Vv,Ff):
 if name=='posteriorDeltoid':
  oo=ps['origin'];ii=ps['insertion'];r0=next(x for x in maprec['rows']if x['mode']=='DQS' and x['elev']==0)
  b=(maproot/'posterior-raw-core2-DQS-0.f32').read_bytes();assert H(b)==r0['sha256'];Y0=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/s
 else:
  m=np.load(io.BytesIO(Z.read(name+'-bindings.npz')));oo=m['origin'];ii=m['insertion'];Y0=np.frombuffer(cdata('0-'+name+'-harmonic-dqs.f32'),'<f4').reshape(-1,3).astype(float)/s
 nodeParts=[V0];ele=[];slices={};offset=len(V0);nE=0;surfaceOnly=None
 for variant in ['boundary','volume20']:
  z=np.load(io.BytesIO(Z.read(f'tetra/{variant}-tets.npz')))if name=='teresMinor'else np.load(root/(variant+'-tets.npz'))if name=='infraspinatus'else np.load(postroot/('original-'+variant+'-tets.npz'))
  W=z['nodesMm'];T=z['elements'].astype(int);BB=z['tetBoundaryIndices'];idx=z['sourceBoundaryIndices'];assert np.max(abs(W[BB]-V0[idx]))<1e-8
  so=z['surfaceOnlyIndices']if 'surfaceOnlyIndices'in z.files else np.empty(0,int)
  if surfaceOnly is None:surfaceOnly=so
  else:assert np.array_equal(surfaceOnly,so)
  assert len(np.unique(np.r_[idx,so]))==len(V0)
  inter=np.setdiff1d(np.arange(len(W)),BB);mp=np.empty(len(W),int);mp[BB]=idx;mp[inter]=np.arange(offset,offset+len(inter));nodeParts.append(W[inter]);offset+=len(inter);T=mp[T];ele.append(T);slices[variant]=slice(nE,nE+len(T));nE+=len(T)
 anatomyPin=oo|ii;surfaceMask=np.zeros(len(V0),bool);surfaceMask[surfaceOnly]=True
 data.append({'name':name,'V':V0,'F':F0,'origin':oo,'ins':ii,'anatomyPin':anatomyPin,'surfaceOnly':surfaceMask,'pin':anatomyPin|surfaceMask,'Y':Y0,'W':np.concatenate(nodeParts),'E':np.concatenate(ele),'slices':slices})
 print('MATERIAL_SETUP',name,len(V0),len(F0),'anatomyPins',int(anatomyPin.sum()),'surfaceOnly',int(surfaceMask.sum()),'numericalPins',int((anatomyPin|surfaceMask).sum()),flush=True)
def aface(X,F):return norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]))/2
W=np.concatenate([d['W']for d in data]);E=[];P0=[];goal=W.copy();ofs=0;eofs=0;weights=np.zeros(len(W))
for d in data:
 d['offset']=ofs;d['vid']=ofs+np.arange(len(d['V']));d['pins']=d['vid'][d['pin']];P0.extend(d['pins']);goal[d['vid']]=d['Y'];d['eofs']=eofs;E.append(d['E']+ofs)
 d['area0']=aface(d['V'],d['F']);d['edges']=np.unique(np.sort(d['F'][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);d['len0']=norm(d['V'][d['edges'][:,0]]-d['V'][d['edges'][:,1]])
 np.add.at(weights,d['vid'][d['F']].ravel(),np.repeat(d['area0']/3,3));ofs+=len(d['W']);eofs+=len(d['E'])
E=np.concatenate(E);P0=np.array(P0);free=np.setdiff1d(np.arange(len(W)),P0);dX=np.stack([W[E[:,i]]-W[E[:,0]]for i in [1,2,3]],axis=2);vol=abs(np.linalg.det(dX))/6;assert vol.min()>0;halfvol=.5*vol;inv=np.linalg.inv(dX);G=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=halfvol[:,None,None]*np.einsum('nik,njk->nij',G,G);rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
Hf=splu((K[free][:,free]+diags(np.maximum(K.diagonal()[free]*1e-7,1e-8))).tocsc());Kp=K[free][:,P0].tocsr()
def deform(X):return np.einsum('tki,tkl->til',X[E],G)
def stat(X):
 j=np.linalg.det(deform(X));rr={}
 for d in data:
  Y0=X[d['vid']];a=aface(Y0,d['F'])/np.maximum(d['area0'],1e-20);e=d['edges'];l=norm(Y0[e[:,0]]-Y0[e[:,1]])/np.maximum(d['len0'],1e-20)
  r={'areaBad':int(((a<.5)|(a>2)).sum()),'edgeBad':int(((l<.5)|(l>2)).sum()),'volumes':{}}
  for k,ss in d['slices'].items():
   u=slice(ss.start+d['eofs'],ss.stop+d['eofs']);z=j[u];v=vol[u];bad=(z<.95)|(z>1.05);r['volumes'][k]={'nonpositive':int((z<=0).sum()),'bandOut':int(bad.sum()),'bandOutFrac':float(v[bad].sum()/v.sum()),'minJ':float(z.min()),'maxJ':float(z.max()),'totalVolumeRatio':float((z*v).sum()/v.sum())}
  rr[d['name']]=r
 return rr
p=fr['meta']['bones']
def rigid(a):
 rows=[]
 for d in data:
  T=d['V'].copy();so=d['surfaceOnly']&~d['anatomyPin'];T[so]+=(d['Y'][so]-T[so])*a
  for mask,k in [(d['origin'],'scapula'),(d['ins'],'humerus')]:
   q=p[k];rest=np.array(q['rest'])/s;pos=np.array(q['p'])/s;rot=Slerp([0,1],Rotation.from_quat([[0,0,0,1],q['q']]))([a]);T[mask]=rot.apply(T[mask]-rest)+rest+a*(pos-rest)
  rows.append(T[d['pin']])
 return np.concatenate(rows)
err=norm(rigid(1)-goal[P0]);print('EXACT_RIGID_ANCHOR_MAX_MM',float(err.max()),flush=True);assert err.max()<.0001
a=next(x for x in qa['rows']if x['id']=='v60DeltPost');Br=np.frombuffer(file(S,a['rest']),'<f4').reshape(-1,3).astype(float)/s;Bp=np.frombuffer(file(S,a['positions']),'<f4').reshape(-1,3).astype(float)/s;BF=np.frombuffer(file(S,a['faces']),'<u4').reshape(-1,3).astype(int)
def frame(T):
 x=T[:,1]-T[:,0];x/=np.maximum(norm(x)[:,None],1e-24);z=np.cross(x,T[:,2]-T[:,0]);z/=np.maximum(norm(z)[:,None],1e-24);y=np.cross(z,x);return np.stack((x,y,z),axis=2)
def axes_all(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);cr=np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3);ax=np.concatenate([na[:,None],nb[:,None],cr],1);ln=norm(ax);ax/=np.maximum(ln[:,:,None],1e-30)
 pa=np.einsum('nvi,nki->nkv',A,ax);pb=np.einsum('nvi,nki->nkv',B,ax);ga=pa.min(2)-pb.max(2);gb=pb.min(2)-pa.max(2);d=np.maximum(ga,gb);d[ln<1e-10]=-np.inf;ax*=np.where(ga>=gb,1.,-1.)[:,:,None];return d,ax
# Three separate contact groups. Do not conflate source-rest overlaps and new pairs.
from scipy.spatial import cKDTree
# Complete broad-phase neighborhood using triangle bounding spheres and expanded AABBs.
# SAT maximum gap filter is conservative for Euclidean near-contact candidates.
def near_pairs(A,B,margin=.30):
 ac=A.mean(1);ar=np.max(norm(A-ac[:,None]),axis=1);bc=B.mean(1);br=np.max(norm(B-bc[:,None]),axis=1);tree=cKDTree(bc);hits=[]
 for st in range(0,len(A),400):
  aa=ac[st:st+400];rr=ar[st:st+400];ls=tree.query_ball_point(aa,rr+br.max()+margin);ii=np.repeat(np.arange(st,st+len(aa)),[len(x)for x in ls]);jj=np.concatenate([np.asarray(i,int)for i in ls])
  ok=norm(ac[ii]-bc[jj])<=ar[ii]+br[jj]+margin;ii=ii[ok];jj=jj[ok];aa=A[ii];bb=B[jj];ok=((aa.min(1)<=bb.max(1)+margin)&(bb.min(1)<=aa.max(1)+margin)).all(1);ii=ii[ok];jj=jj[ok]
  for j0 in range(0,len(ii),4000):
   i=ii[j0:j0+4000];j=jj[j0:j0+4000];gap,_=sat(A[i],B[j]);k=gap<=margin;hits.extend(zip(i[k].tolist(),j[k].tolist()))
 return set(hits)
class Group:
 def __init__(self,A,B):
  self.A=A;self.B=B;self.n=A['name']+'/'+B['name'];self.B0=B['V'];self.BF=B['F'];self.B1=B['Y'];self.p0=A['V'];self.f=A['F']
  self.r,self.ru,_=enumerate_pairs(self.p0[self.f],self.B0[self.BF]);self.dqs,self.dqsu,_=enumerate_pairs(A['Y'][self.f],self.B1[self.BF])
  self.planes={};self.unknown=set();self.infeas=set();self.lam={};self.active=None
 def bpos(self,X):return X[self.B['vid']]
 def pair(self,X):
  h,u,_=enumerate_pairs(X[self.A['vid']][self.f],self.bpos(X)[self.BF]);return h,u
 def refresh(self,X,margin=.30):
  xa=X[self.A['vid']];xb=self.bpos(X);near=near_pairs(xa[self.f],xb[self.BF],margin)
  # Keep remembered constraints if still close; new potential contacts are bound before optimization.
  U=sorted(near-self.r-self.ru);self.unknown=set();self.infeas=set();new={};newLam={};planeAudit={'newAxisChosen':0,'oldInfeasibleNewFeasible':0,'falseConstraintAvoided':0,'oldFeasible':0,'newFeasible':0,'oldMaxViolation':0.,'newMaxViolation':0.}
  for chunk in range(0,len(U),2500):
   u=U[chunk:chunk+2500];ix=np.asarray(u,int);i=ix[:,0];j=ix[:,1];A0=self.p0[self.f[i]];B0=self.B0[self.BF[j]];A1=xa[self.f[i]];B1=xb[self.BF[j]]
   d,n=axes_all(A0,B0);ra=frame(A1)@np.transpose(frame(A0),(0,2,1));rb=frame(B1)@np.transpose(frame(B0),(0,2,1))
   # Try normals transported from either actual triangle as well as unchanged original directions.
   ns=np.concatenate([np.einsum('nij,nkj->nki',ra,n),np.einsum('nij,nkj->nki',rb,n),n],axis=1)
   valid=np.tile(d>1e-7,(1,3))
   # Add exact CURRENT SAT axes only when the original source triangles are
   # also strictly separated along that axis, and choose the original side.
   # This is a broader valid support search, not a lowered gap or pin threshold.
   _,cur=axes_all(A1,B1)
   ar=np.einsum('nvi,nki->nkv',A0,cur);br=np.einsum('nvi,nki->nkv',B0,cur)
   gpos=ar.min(2)-br.max(2);gneg=br.min(2)-ar.max(2)
   cur=cur*np.where(gpos>=gneg,1.,-1.)[:,:,None]
   cv=(np.maximum(gpos,gneg)>1e-7)&(norm(cur)>.999)
   oldN=ns.shape[1];ns=np.concatenate([ns,cur],axis=1);valid=np.concatenate([valid,cv],axis=1)
   ag=np.einsum('nvi,nki->nkv',A1,ns);bg=np.einsum('nvi,nki->nkv',B1,ns);gap=ag.min(2)-bg.max(2)
   apin=self.A['pin'][self.f[i]];bpin=self.B['pin'][self.BF[j]]
   amin=np.where(apin[:,None,:],ag,np.inf).min(2);bmax=np.where(bpin[:,None,:],bg,-np.inf).max(2)
   ok=valid & (amin>=bmax+.0005);gap[~ok]=-np.inf;choices=gap.argmax(1)
   oldg=gap[:,:oldN].max(1);bestg=gap.max(1);oldok=np.isfinite(oldg);newok=np.isfinite(bestg)
   planeAudit['oldFeasible']+=int(oldok.sum());planeAudit['newFeasible']+=int(newok.sum())
   planeAudit['oldInfeasibleNewFeasible']+=int((~oldok&newok).sum())
   planeAudit['falseConstraintAvoided']+=int((oldok&(oldg<.0005)&(bestg>=.0005)).sum())
   planeAudit['newAxisChosen']+=int(((gap.argmax(1)>=oldN)&newok).sum())
   if oldok.any():planeAudit['oldMaxViolation']=max(planeAudit['oldMaxViolation'],float(np.maximum(.0005-oldg[oldok],0).max()))
   if newok.any():planeAudit['newMaxViolation']=max(planeAudit['newMaxViolation'],float(np.maximum(.0005-bestg[newok],0).max()))

   for z,key in enumerate(u):
    if not valid[z].any():self.unknown.add(key);continue
    if not ok[z].any():self.infeas.add(key);continue
    l=choices[z];nn=ns[z,l];new[key]=nn
    # Multipliers belong to an actual separating plane. Reset for significantly altered normals.
    newLam[key]=self.lam.get(key,np.zeros((3,3))) if key in self.planes and nn@self.planes[key]>.90 else np.zeros((3,3))
  print('EXTENDED_SUPPORT',self.n,json.dumps(planeAudit),flush=True);self.planeAudit=planeAudit
  self.planes=new;self.lam=newLam
  if not new:self.active=None;return len(near)
  keys=sorted(new);ij=np.array(keys,int);n=np.stack([new[k]for k in keys]);A=self.A['vid'][self.f[ij[:,0]]];B=self.B['vid'][self.BF[ij[:,1]]]
  ca=np.bincount(ij[:,0],minlength=len(self.f));cb=np.bincount(ij[:,1],minlength=len(self.BF));w=np.minimum(self.A['area0'][ij[:,0]]/np.maximum(ca[ij[:,0]],1),self.B['area0'][ij[:,1]]/np.maximum(cb[ij[:,1]],1))
  w=np.maximum(w,1e-4);lm=np.array([newLam[k]for k in keys]);self.active=(A,B,n,w,lm,keys)
  return len(near)
 def constraint(self):return self.active
 def update_lambda(self,X,kc):
  if self.active is None:return {'maxViolation':0.,'positiveViolation':0,'planeCount':0}
  A,B,n,w,lm,keys=self.active;pa=np.einsum('nvi,ni->nv',X[A],n);pb=np.einsum('nvi,ni->nv',X[B],n)
  gap=pb[:,None,:]-pa[:,:,None]+.0005
  z=np.maximum(lm+kc*gap,0.);self.lam=dict(zip(keys,z))
  return {'maxViolation':float(np.maximum(gap,0).max()),'positiveViolation':int((gap.max((1,2))>1e-7).sum()),'positiveVertexPairConstraints':int((gap>1e-7).sum()),'planeCount':len(keys),'maxLambda':float(z.max())}
groups=[Group(data[0],data[1]),Group(data[0],data[2]),Group(data[1],data[2])]
for g in groups:print('GROUP_BASE',g.n,'rest',len(g.r),'restUnresolved',len(g.ru),'DQS',len(g.dqs),'new',len(g.dqs-g.r),flush=True)
from bone_obstacle0900 import BoneObstacle
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
import vtk
AT=P('/tmp/upper-limb-atlas');bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
obstacles=[]
for d in data:
 for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]:
  obstacles.append(BoneObstacle(d,Bone(fn,p[k]),p[k],k))
from determinant_guard0930 import determinant_coefficients,positive_segment,optimize_guarded,EPS
from surface_shape_barrier0900 import SurfaceShapeBarrier
shape=[]
for d in data:
 sf=d['surfaceOnly'][d['F']].all(1);assert sf.sum()==(16 if d['name']=='posteriorDeltoid' else 0);shape.append(SurfaceShapeBarrier(d,sf))
from fixed_neighbor_support1030 import FixedSurfaceSupport
neighborObstacles=[]
postD=next(d for d in data if d['name']=='posteriorDeltoid')
for k in ['v60DeltMid','v59TrapLower','v59TrapMiddle']:
 qq=next(z for z in qa['rows']if z['id']==k)
 B0=np.frombuffer(file(S,qq['rest']),'<f4').reshape(-1,3).astype(float)/s;B1=np.frombuffer(file(S,qq['positions']),'<f4').reshape(-1,3).astype(float)/s;BF=np.frombuffer(file(S,qq['faces']),'<u4').reshape(-1,3).astype(int)
 neighborObstacles.append(FixedSurfaceSupport(postD,B0,B1,BF,k,enumerate_pairs,sat))
def neighbor_measure(o,X,a):
 h,u,_=o.oracle(X[o.d['vid']][o.d['F']],o.pose(a)[o.G]);return {'name':o.name,'actualPairs':len(h),'newVersusSourceRest':len(h-o.r),'newVersusDQS':len(h-o.dqs),'unresolved':len(u)}
mu=1.;bulk=100.;bandLam=150.;jfloor=.15;soft=.006*weights;pre=np.sqrt(np.maximum(K.diagonal()[free]*(mu+(bulk+bandLam)*.06)+soft[free]+weights[free]*20,1e-6))
basePre=pre.copy(); useContactPre=False
def phi(J):
 if (J<=EPS).any():raise ValueError('uncertified material determinant in objective')
 l=np.log(J);bl=np.maximum(l-np.log(1.05),0)-np.maximum(np.log(.95)-l,0);v=-mu*l+bulk*.5*l*l+bandLam*.5*bl*bl;pd=(-mu+bulk*l+bandLam*bl)/J;return v,pd
X=W.copy();logs=[];t0=time.monotonic();predictLog=[];
from os import replace as atomic_replace

def checkpoint(a,phase,X):
 fields={'nodesMm':X,'elements':E}
 for j,g in enumerate(groups):
  keys=sorted(g.planes);fields[f'group{j}keys']=np.asarray(keys,int).reshape(-1,2);fields[f'group{j}planes']=np.asarray([g.planes[k]for k in keys],float).reshape(-1,3);fields[f'group{j}lambda']=np.asarray([g.lam[k]for k in keys],float).reshape(-1,3,3)
 for j,b in enumerate(obstacles):
  keys=sorted(b.normals);fields[f'bone{j}keys']=np.asarray(keys,int);fields[f'bone{j}normals']=np.asarray([b.normals[k]for k in keys],float).reshape(-1,3);fields[f'bone{j}lambda']=np.asarray([b.lam[k]for k in keys],float)
 for j,o in enumerate(neighborObstacles):
  keys=sorted(o.planes);fields[f'neighbor{j}keys']=np.asarray(keys,int).reshape(-1,2);fields[f'neighbor{j}planes']=np.asarray([o.planes[k]for k in keys],float).reshape(-1,3);fields[f'neighbor{j}lambda']=np.asarray([o.lam[k]for k in keys],float).reshape(-1,3,3)
 p=OUT/'checkpoint-next.npz';np.savez_compressed(p,**fields);q=OUT/'checkpoint.npz';atomic_replace(p,q)
 meta={'a':float(a),'phase':phase,'nodesSHA':H(q.read_bytes()),'minExactDet':float(np.linalg.det(deform(X)).min()),'elapsedSec':time.monotonic()-t0,'releaseReady':False,'scope':'same static numerical task only; exact candidate not accepted'};tmp=OUT/'checkpoint-next.json';tmp.write_text(json.dumps(meta,indent=2));atomic_replace(tmp,OUT/'checkpoint.json')

def run(a,X,kc,maxiter,phase,predict):
 pg=rigid(a)if a<1-1e-10 else goal[P0]
 if not np.array_equal(X[P0],pg):raise ValueError('static endpoint pins mismatched')
 assert np.linalg.det(deform(X)).min()>EPS
 base=X.copy();T=W+a*(goal-W);T[P0]=pg;near=[g.refresh(X,.30)for g in groups];cs=[g.constraint()for g in groups];cs=[c for c in cs if c is not None];boneBefore=[b.refresh(X,a,.5)for b in obstacles];neighborBefore=[o.refresh(X,a,.30)for o in neighborObstacles];print('ACTIVE_SETUP',a,phase,near,[len(g.planes)for g in groups],json.dumps({'bone':boneBefore,'actualNeighbors':neighborBefore}),flush=True)
 pre=basePre.copy()
 if useContactPre:
  # Positive diagonal approximation of actual active contact Hessians. No change
  # to objective, source, constraint thresholds, or fixed nodes.
  diagonal=np.zeros(len(W))
  for aa,bb,n,w,lm,keys in cs:
   pa=np.einsum('nvi,ni->nv',X[aa],n);pb=np.einsum('nvi,ni->nv',X[bb],n)
   active=(lm+kc*(pb[:,None,:]-pa[:,:,None]+.0005)>0)
   np.add.at(diagonal,aa.ravel(),(kc*w[:,None]*active.sum(2)).ravel())
   np.add.at(diagonal,bb.ravel(),(kc*w[:,None]*active.sum(1)).ravel())
  for O in obstacles:
   if O.active is None:continue
   ids,bary,n,bias,w,lm,sel=O.active
   q=np.einsum('nvi,nv->ni',X[ids],bary);active=(lm+kc*(bias-np.einsum('ni,ni->n',n,q))>0)
   np.add.at(diagonal,ids.ravel(),(kc*w[:,None]*active[:,None]*bary*bary).ravel())
  for O in neighborObstacles:
   if O.active is None:continue
   ids,B,n,w,lm,keys=O.active;pa=np.einsum('nvi,ni->nv',X[ids],n);pb=np.einsum('nvi,ni->nv',B,n)
   active=(lm+kc*(pb[:,None,:]-pa[:,:,None]+.0005)>0)
   np.add.at(diagonal,ids.ravel(),(kc*w[:,None]*active.sum(2)).ravel())
  pre=np.sqrt(basePre**2+diagonal[free])
  assert np.isfinite(pre).all() and (pre>=basePre).all()
  print('CONTACT_DIAGONAL',json.dumps({'minRatio':float((pre/basePre).min()),'maxRatio':float((pre/basePre).max()),'medianRatio':float(np.median(pre/basePre)),'affected':int((diagonal[free]>0).sum())}),flush=True)
 def fun(u):
  Y=base.copy();Y[free]+=u.reshape(-1,3)/pre[:,None];A=deform(Y);J=np.linalg.det(A);v,pd=phi(J);err=Y-T
  val=float(np.sum(halfvol*(mu*.5*((A*A).sum((1,2))-3)+v))+.5*np.sum(soft*norm(err)**2))
  C=np.stack([np.cross(A[:,:,1],A[:,:,2]),np.cross(A[:,:,2],A[:,:,0]),np.cross(A[:,:,0],A[:,:,1])],axis=2);P=mu*A+pd[:,None,None]*C;g=np.zeros_like(W);tmp=np.einsum('tij,tkj->tki',P,G)*halfvol[:,None,None];np.add.at(g,E.ravel(),tmp.reshape(-1,3));g+=soft[:,None]*err
  for aa,bb,n,w,lm,keys in cs:
   pa=np.einsum('nvi,ni->nv',Y[aa],n);pb=np.einsum('nvi,ni->nv',Y[bb],n);gap=pb[:,None,:]-pa[:,:,None]+.0005
   # All nine vertex support inequalities: same complete triangle separation, smooth squared hinge even at tied supporting vertices.
   zz=np.maximum(lm+kc*gap,0.);val+=np.sum(w[:,None,None]*(zz*zz-lm*lm)/(2*kc));fa=-(w[:,None]*zz.sum(2))[:,:,None]*n[:,None,:];fb=(w[:,None]*zz.sum(1))[:,:,None]*n[:,None,:];np.add.at(g,aa.ravel(),fa.reshape(-1,3));np.add.at(g,bb.ravel(),fb.reshape(-1,3))
  for O in obstacles:val+=O.energy_grad(Y,g,kc)
  for Sbar in shape:val+=Sbar.energy_grad(Y,g,20.,20.)
  for Nbar in neighborObstacles:val+=Nbar.energy_grad(Y,g,kc)
  return val,(g[free]/pre[:,None]).ravel()
 u=np.zeros(len(free)*3)
 if not logs:
  v=np.random.default_rng(81).normal(size=u.shape);v/=np.linalg.norm(v);f,g=fun(u);h=1e-4;Z=np.zeros_like(base);Z[free]=v.reshape(-1,3)/pre[:,None]
  while min(np.linalg.det(deform(base+h*Z)).min(),np.linalg.det(deform(base-h*Z)).min())<=EPS and h>1e-8:h*=.1
  assert h>=1e-8;fd=(fun(u+h*v)[0]-fun(u-h*v)[0])/(2*h);print('GRADIENT',fd,float(g@v),'h',h,flush=True)
  assert abs(fd-g@v)<3e-3*max(1,abs(fd))
 res=optimize_guarded(fun,base,free,pre,deform,maxiter=maxiter,gtol=1e-5)
 X=base.copy();X[free]+=res.x.reshape(-1,3)/pre[:,None];assert np.array_equal(X[P0],pg);r={'a':float(a),'phase':phase,'kc':kc,'iter':int(res.nit),'converged':bool(res.success),'energy':float(res.fun),'gradInf':float(np.max(abs(res.jac))),'metrics':stat(X),'elapsedSec':time.monotonic()-t0,'certificate':{'message':res.message,'checks':res.certificateChecks,'backtracks':res.backtracks,'minAcceptedStep':res.minAcceptedStep,'minAcceptedDet':res.minAcceptedDet}}
 r['contact']=[{'group':g.n,'pairCount':len(h),'newVersusRest':len(h-g.r),'newVersusDQS':len(h-g.dqs),'unresolved':len(u),'newUnresolved':len(u-g.ru),'planeCount':len(g.planes),'unknown':len(g.unknown),'pinInfeasible':len(g.infeas),'AL':g.update_lambda(X,kc)}for g in groups for h,u in [g.pair(X)]]
 r['bone']=[{**b.measure(X,a),'AL':b.update_lambda(X,kc)}for b in obstacles];r['actualNeighbors']=[{**neighbor_measure(o,X,a),'AL':o.update_lambda(X,kc)}for o in neighborObstacles]
 logs.append(r);print('STEP',json.dumps(r),flush=True);(OUT/'progress.json').write_text(json.dumps({'scope':'research coupled material/contact homotopy','rows':logs,'predictionCertificates':predictLog,'releaseReady':False},indent=2));checkpoint(a,phase,X)
 if time.monotonic()-t0>1280:raise TimeoutError('saved exact positive numerical checkpoint; static solve incomplete')
 return X
# Compare two independent correctors on exactly the same incomplete static checkpoint.
# Do not advance numerical parameter or treat failure as an accepted physical angle.
import copy,shutil
resumeDir=P('/tmp/feasible1000')
meta=json.load(open(resumeDir/'checkpoint.json'));assert H((resumeDir/'checkpoint.npz').read_bytes())==meta['nodesSHA']
cp=np.load(resumeDir/'checkpoint.npz');assert np.array_equal(cp['elements'],E)
a=float(meta['a']);X0=cp['nodesMm'].copy();assert np.array_equal(X0[P0],rigid(a));assert np.linalg.det(deform(X0)).min()>EPS
def reset():
 for j,g in enumerate(groups):
  keys=[tuple(k)for k in cp[f'group{j}keys'].tolist()];g.planes=dict(zip(keys,cp[f'group{j}planes'].copy()));g.lam=dict(zip(keys,cp[f'group{j}lambda'].copy()));g.active=None
 for j,b in enumerate(obstacles):
  keys=cp[f'bone{j}keys'].tolist();b.normals=dict(zip(keys,cp[f'bone{j}normals'].copy()));b.lam=dict(zip(keys,cp[f'bone{j}lambda'].tolist()));b.active=None
 for o in neighborObstacles:o.planes={};o.lam={};o.active=None
def measure(X):
 return {'metrics':stat(X),'contact':[{'group':g.n,'newRest':len(h-g.r),'newDQS':len(h-g.dqs),'unresolved':len(u)}for g in groups for h,u in [g.pair(X)]],'bones':[b.measure(X,a)for b in obstacles],'neighbors':[neighbor_measure(o,X,a)for o in neighborObstacles],'minJ':float(np.linalg.det(deform(X)).min()),'pinsExact':bool(np.array_equal(X[P0],X0[P0]))}
baseline=measure(X0);print('SAME_PARAMETER_BASELINE',json.dumps(baseline),flush=True)
for useContactPre in [False]:
 reset();logs.clear();tag='extended-source-compatible-axis'
 Y=run(a,X0.copy(),800.,70,tag,False)
 check=measure(Y);check['solver']=logs[-1];check['planeAudit']=[{'group':g.n,**g.planeAudit}for g in groups]+[{'group':g.name,**g.planeAudit}for g in neighborObstacles]
 (OUT/(tag+'.json')).write_text(json.dumps(check,indent=2));shutil.copy2(OUT/'checkpoint.npz',OUT/(tag+'-checkpoint.npz'))
 print('SAME_PARAMETER_CANDIDATE',tag,json.dumps(check),flush=True)
(OUT/'baseline.json').write_text(json.dumps(baseline,indent=2))
