"""Targeted free-point correction of actual raw bone-linear posterior candidate.
Preserve fixed groups, visible silhouette, shape and sampled relative bone nonworsening.
Rest-safe exact 101 RAW LINEAR baseline. Both conforming tetra discretizations constrain harmonic local volume relative nonworsening. Research only."""
from pathlib import Path as P
import numpy as np,json,hashlib,time
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,vstack
from scipy.sparse.csgraph import dijkstra
import io,zipfile,zlib,gzip,os,sys,vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.spatial.transform import Rotation
Rdir=P('research');s=.00555;H=lambda b:hashlib.sha256(b).hexdigest();AT=P(os.environ.get('ATLAS_CACHE','/tmp/upper-limb-atlas'))
def pack(name):
 m=json.loads((Rdir/f'v077-20261229-0530-{name}-manifest.json').read_text());a=[]
 for p in m['parts']:
  b=(Rdir/p['name']).read_bytes();assert len(b)==p['bytes']and H(b)==p['sha256'];a.append(b)
 b=b''.join(a);assert H(b)==m['sha256'];return b,m
raw=P(sys.argv[1]).read_bytes();assert H(raw)=='1130c607a8446bd8e138d6a38eb9972b952d7f7ee9948fa523fc7ac23fe38e30';Z=zipfile.ZipFile(io.BytesIO(raw))
def get(n):
 k=[x for x in Z.namelist()if x.rsplit('/',1)[-1]==n];assert len(k)==1,n;return Z.read(k[0])
R=json.loads(get('receipt.json'));z,zm=pack('restsafe-topology');top=np.load(io.BytesIO(z));raw,rm=pack('restsafe-linear');rr=next(x for x in rm['rows']if x['elev']==101);b=zlib.decompress(raw[rr['offset']:rr['offset']+rr['packedBytes']]);assert H(b)==rr['sha256']
proof=json.loads(gzip.decompress((Rdir/'v077-20261229-0530-final-proof.json.gz').read_bytes()));patch=next(x for x in proof['restsafe-bone/receipt.json']['rows']if x['elev']==101 and x['relativeStaticPass']);assert patch['actualRestSafeBaseSha']==H(b);bits=np.frombuffer(b,'<u4').reshape(-1,3).copy();dc=np.array(patch['deltaUint32'],dtype='<u4');bits[dc[:,0]]=dc[:,1:];assert H(bits.tobytes())==patch['candidateSha'];corrected=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/s;rawBaselineSha=H(b)
class Bone:
 def __init__(self,fn,rig):
  r=vtk.vtkSTLReader();r.SetFileName(str(AT/fn));r.Update();poly=vtk.vtkPolyData();poly.DeepCopy(r.GetOutput());xyz=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(xyz[:,0]+14),1.70/s+xyz[:,2]-1341,xyz[:,1]+72+.08/s];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));poly.SetPoints(pts);self.poly=poly;self.d=vtk.vtkImplicitPolyDataDistance();self.d.SetInput(poly);self.rot=Rotation.from_quat(rig['q']);self.p=np.array(rig['p'])/s;self.rest=np.array(rig['rest'])/s;self.lo=v.min(0);self.hi=v.max(0)
 def back(self,z):return self.rot.inv().apply(z-self.p)+self.rest
 def signed(self,z,pose=True,margin=0):
  Z=self.back(z)if pose else z;v=np.linalg.norm(np.maximum(np.maximum(self.lo-Z,Z-self.hi),0),axis=1);ix=np.flatnonzero(v<=margin)
  for i in ix:v[i]=self.d.EvaluateFunction(Z[i])
  return v
 def grad(self,z):
  Z=self.back(z);v=np.empty_like(Z)
  for i,a in enumerate(Z):g=[0.,0.,0.];self.d.EvaluateGradient(a,g);v[i]=g
  return self.rot.apply(v)

OUT=P('test-results/v077-volume-aware-contact-0600');OUT.mkdir(parents=True,exist_ok=True)
norm=lambda x:np.linalg.norm(x,axis=-1)
def area(x,F):return np.cross(x[F[:,1]]-x[F[:,0]],x[F[:,2]]-x[F[:,0]])
def excess(a):return np.maximum(.5-a,0)+np.maximum(a-2,0)
def edges(F):return np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
def mat3(vm,coef,rhs,n,abs_coef=None,tcoef=None):
 vm=np.asarray(vm);coef=np.asarray(coef);assert coef.shape==vm.shape+(3,);m=len(vm);valid=vm>=0;idx=np.where(valid[:,:,None],3*vm[:,:,None]+np.arange(3),-1);ok=idx>=0
 row=np.broadcast_to(np.arange(m)[:,None,None],idx.shape)[ok];col=idx[ok];data=coef[ok]
 if abs_coef is not None:
  c=np.broadcast_to(abs_coef,coef.shape);row=np.r_[row,row];col=np.r_[col,col+3*n];data=np.r_[data,c[ok]]
 if tcoef is not None:row=np.r_[row,np.arange(m)];col=np.r_[col,np.full(m,6*n)];data=np.r_[data,np.broadcast_to(tcoef,(m,))]
 return coo_matrix((data,(row,col)),shape=(m,6*n+1)).tocsr(),np.asarray(rhs)

from scipy.sparse.linalg import splu
tetBytes=P(sys.argv[2]).read_bytes();assert H(tetBytes)=='135518ba25cc636f83b0b141118ea4cd0e384ab1683b371c254fc80b6184d24b';tetZip=zipfile.ZipFile(io.BytesIO(tetBytes))
def tetfile(name):
 return np.load(io.BytesIO(tetZip.read(next(x for x in tetZip.namelist()if x.endswith(name+'-tets.npz')))))
def tetraGrad(X,T):
 return np.stack([X[T[:,i]]-X[T[:,0]]for i in [1,2,3]],axis=2)
class VolumeGuard:
 def __init__(self,name,V,Y,ids,n):
  from scipy.sparse import csr_matrix
  self.name=name;self.ids=ids;self.n=n;self.N=tetfile(name);T=self.T=self.N['elements'].astype(int);W=self.W=self.N['nodesMm'];I=self.I=self.N['tetBoundaryIndices'].astype(int);idx=self.idx=self.N['sourceBoundaryIndices'].astype(int)
  assert np.max(norm(W[I]-V[idx]))<1e-7
  self.map=np.full(len(V),-1,int);self.map[idx]=I;nodes=self.map[ids];self.active=nodes>=0
  self.interior=np.setdiff1d(np.arange(len(W)),I)
  E0=tetraGrad(W,T);self.det0=np.linalg.det(E0);self.absvol=abs(self.det0)/6;inv=np.linalg.inv(E0);g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=self.absvol[:,None,None]*np.einsum('nik,njk->nij',g,g)
  rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
  P0=W.copy();P0[I]=Y[idx]
  mapR=nodes[self.active];mapC=np.flatnonzero(self.active);rows=list(mapR);cols=list(mapC);vals=[1.]*len(mapR)
  if len(self.interior):
   invK=splu(K[self.interior][:,self.interior].tocsc());P0[self.interior]=invK.solve(-K[self.interior][:,I]@Y[idx])
   dense=invK.solve(-K[self.interior][:,mapR].toarray());ii,jj=np.nonzero(dense)
   rows.extend(self.interior[ii].tolist());cols.extend(mapC[jj].tolist());vals.extend(dense[ii,jj].tolist())
  self.M=coo_matrix((vals,(rows,cols)),shape=(len(W),n)).tocsr();self.base=P0;self.j0=np.linalg.det(tetraGrad(P0,T))/self.det0
  self.oldBad=np.maximum(.95-self.j0,0)+np.maximum(self.j0-1.05,0);self.lo=np.minimum(.95,self.j0);self.hi=np.maximum(1.05,self.j0)
  self.selected=set(np.flatnonzero(np.isin(T,mapR).any(1)).tolist());self.initial=len(self.selected)
  print('volume guard',name,'tet',len(T),'interior',len(self.interior),'direct affected',self.initial,'active raw',len(mapR),flush=True)
 def coords(self,dx):return self.base+self.M@dx
 def evaluate(self,dx,collect=False):
  j=np.linalg.det(tetraGrad(self.coords(dx),self.T))/self.det0;b=np.maximum(.95-j,0)+np.maximum(j-1.05,0);new=(b>0)&(self.oldBad==0);worse=b>self.oldBad+1e-5;inv=(j<=0)&(self.j0>0)
  if collect:self.selected.update(np.flatnonzero(new|worse|inv).tolist())
  return {'guard':self.name,'baseNonpositive':int((self.j0<=0).sum()),'candidateNonpositive':int((j<=0).sum()),'newNonpositive':int(inv.sum()),'newBandOut':int(new.sum()),'relativeBandWorse':int(worse.sum()),'signedTotalRatio':float(np.sum(j*self.absvol)/sum(self.absvol)),'selectedCuts':len(self.selected),'pass':bool(not(new|worse|inv).any())}
 def constraints(self,dx):
  Q=self.coords(dx);ii=np.array(sorted(self.selected),int);T=self.T[ii];A=tetraGrad(Q,T);u,v,w=[A[:,:,k]for k in range(3)];g1=np.cross(v,w)/self.det0[ii,None];g2=np.cross(w,u)/self.det0[ii,None];g3=np.cross(u,v)/self.det0[ii,None];gg=np.stack([-g1-g2-g3,g1,g2,g3],1);j=np.linalg.det(A)/self.det0[ii]
  row=np.repeat(np.arange(len(ii)),4);nodes=T.ravel();rs=[];cs=[];ds=[]
  for k in range(3):
   D=coo_matrix((gg[:,:,k].ravel(),(row,nodes)),shape=(len(ii),len(Q))).tocsr()@self.M;D=D.tocoo();rs.append(D.row);cs.append(3*D.col+k);ds.append(D.data)
  A=coo_matrix((np.concatenate(ds),(np.concatenate(rs),np.concatenate(cs))),shape=(len(ii),6*self.n+1)).tocsr()
  shift=A@np.r_[dx.ravel(),np.zeros(3*self.n+1)]
  return [(A,self.hi[ii]-j+shift),(-A,j-self.lo[ii]-shift)]

rows=[]
for e in [101]:
 pose=next(x for x in R['source']if x['elev']==e);r=next(x for x in pose['rows']if x['id']=='v60DeltPost');q=top;X=q['positionsMm'];F=q['faces'].astype(int);wb=get(r['weights']['file'].rsplit('/',1)[-1]);assert H(wb)==r['weights']['sha'];w=np.frombuffer(wb,'<f4')[q['clusterIndices']];pin=(w==0)|(w==1);Y=corrected;assert not pin[dc[:,0]].any();assert int(pin.sum())==561
 E=edges(F);A0=norm(area(X,F));L=norm(X[E[:,1]]-X[E[:,0]]);ar=norm(area(Y,F))/A0;er=norm(Y[E[:,1]]-Y[E[:,0]])/L;EA=excess(ar);EE=excess(er);n0=area(Y,F);bones={k:Bone(fn,pose['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
 # True visible tip must remain exact: the contact work is not allowed to reinstate flap.
 Q=np.array(pose['meta']['pv']).reshape(4,4);t=np.c_[Y*s,np.ones(len(Y))]@Q;px=(.5+.5*t[:,0]/t[:,3])*pose['meta']['camera']['w'];tip=px<=px.min()+8.
 # Humerus hotspot anchors from actual vertices/edge midpoints/face centroids.
 allsid=np.r_[np.c_[np.arange(len(X)),np.arange(len(X)),np.arange(len(X))],np.c_[E,E[:,0]],F];allb=np.r_[np.c_[np.ones(len(X)),np.zeros((len(X),2))],np.c_[np.full((len(E),2),.5),np.zeros(len(E))],np.full((len(F),3),1/3)]
 sampleAll=lambda z:(z[allsid]*allb[:,:,None]).sum(1);hb=bones['humerus'];dp=np.maximum(-hb.signed(sampleAll(Y)),0)-np.maximum(-hb.signed(sampleAll(X),False),0);pmax=float(dp.max());targets=np.unique(allsid[dp>max(.3,pmax-.9)]);G=coo_matrix((np.r_[L,L],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X))).tocsr();dist=dijkstra(G,indices=targets,min_only=True)
 trial=[];best=None
 def vol(X):return float(np.einsum('ij,ij->i',X[F[:,0]],np.cross(X[F[:,1]],X[F[:,2]])).sum()/6)
 vref=vol(X);vbase=vol(Y);assert vref>0;vmin=min(.95*vref,vbase);vmax=max(1.05*vref,vbase)
 def volumeGradient(P0):
  g=np.zeros_like(P0)
  for a,b,c in [(0,1,2),(1,2,0),(2,0,1)]:np.add.at(g,F[:,a],np.cross(P0[F[:,b]],P0[F[:,c]])/6)
  return g
 for rad,cap in [(8,.65),(14,1.2)]:
  ids=np.flatnonzero((dist<=rad)&~pin&~tip);n=len(ids);vm=np.full(len(X),-1,int);vm[ids]=np.arange(n);fi=np.flatnonzero((vm[F]>=0).any(1));ei=np.flatnonzero((vm[E]>=0).any(1));Fr=F[fi];Er=E[ei];Frvm=vm[Fr];Ervm=vm[Er]
  # affected sample points and dense subfaces for all baseline hotspots
  bar=np.array([[i/4,j/4,1-(i+j)/4]for i in range(5)for j in range(5-i)])
  HF=np.flatnonzero((dist[F].min(1)<=rad+1)&(norm(area(Y,F))>0))
  sid=np.r_[allsid[(vm[allsid]>=0).any(1)],np.repeat(F[HF],len(bar),axis=0)];sb=np.r_[allb[(vm[allsid]>=0).any(1)],np.tile(bar,(len(HF),1))];svm=vm[sid];sample=lambda z:(z[sid]*sb[:,:,None]).sum(1);S=sample(X);Ysample=sample(Y);basePen={};allow={}
  for k,B in bones.items():
   sr=np.maximum(-B.signed(S,False),0);old=np.maximum(-B.signed(Ysample),0)-sr;basePen[k]=(sr,old);allow[k]=sr+np.maximum(old,.1)
  targetmax=max(pmax,float(basePen['humerus'][1].max()));guards=[VolumeGuard(name,X,Y,ids,n) for name in ['boundary','volume20']]
  def evaluate(z,label):
   P0=(z*s).astype('<f4').astype(float)/s;P0[pin|tip]=Y[pin|tip];a=norm(area(P0,F))/A0;ee=norm(P0[E[:,1]]-P0[E[:,0]])/L;ad=excess(a);ed=excess(ee);rec={'label':label,'areaWorse':int((ad>EA+1e-5).sum()),'newArea':int(((ad>0)&(EA==0)).sum()),'edgeWorse':int((ed>EE+1e-5).sum()),'newEdge':int(((ed>0)&(EE==0)).sum()),'inverted':int((np.einsum('ij,ij->i',area(P0,F),n0)<0).sum()),'shapeAreaBad':int((ad>0).sum()),'shapeEdgeBad':int((ed>0).sum()),'maxMoveMm':float(norm(P0-Y).max()),'moved':int((P0!=Y).any(1).sum()),'bone':{}}
   rec['signedVolumeBefore']=vbase/vref;rec['signedVolumeAfter']=vol(P0)/vref;rec['volumeRelativeNonworse']=bool(vmin-1e-5<=vol(P0)<=vmax+1e-5);rec['shapePass']=not any(rec[k]for k in ('areaWorse','newArea','edgeWorse','newEdge','inverted'))and rec['volumeRelativeNonworse']
   if rec['shapePass']:
    z=sample(P0)
    for k,B in bones.items():
     sr,old=basePen[k];new=np.maximum(-B.signed(z),0)-sr;rec['bone'][k]={'new':int(((new>.1)&(old<=.1)).sum()),'worse':int((new>np.maximum(.1,old)+1e-6).sum()),'maxBefore':float(old.max()),'maxAfter':float(new.max())}
   rec['volumeGuards']=[g.evaluate(P0[ids]-Y[ids],collect=True)for g in guards];rec['pass']=rec['shapePass'] and len(rec['bone'])==3 and all(x['new']==0 and x['worse']==0 for x in rec['bone'].values())and all(x['pass']for x in rec['volumeGuards']);return rec,P0
  def constraints(dx):
   z=Y.copy();z[ids]+=dx;u=z[Fr[:,1]]-z[Fr[:,0]];v=z[Fr[:,2]]-z[Fr[:,0]];cr=np.cross(u,v);a=norm(cr);nrm=cr/np.maximum(a[:,None],1e-20);ratio=a/A0[fi];g1=np.cross(v,nrm)/A0[fi,None];g2=np.cross(nrm,u)/A0[fi,None];g=np.stack([-g1-g2,g1,g2],1)
   d=z[Er[:,1]]-z[Er[:,0]];l=norm(d);re=l/L[ei];g0=d/np.maximum(l[:,None],1e-20)/L[ei,None];ge=np.stack([-g0,g0],1)
   allD=np.zeros_like(Y);allD[ids]=dx;af=(g*allD[Fr]).sum((1,2));ae=(ge*allD[Er]).sum((1,2));am=.0002/np.maximum(np.sqrt(A0[fi,None,None]),.12);em=.0002/np.maximum(L[ei,None,None],.12)
   mats=[mat3(Frvm,g,np.maximum(ar[fi],2)-ratio+af,n,am),mat3(Frvm,-g,ratio-np.minimum(ar[fi],.5)-af,n,am),mat3(Ervm,ge,np.maximum(er[ei],2)-re+ae,n,em),mat3(Ervm,-ge,re-np.minimum(er[ei],.5)-ae,n,em)]
   zsample=sample(z)
   for k,B in bones.items():
    sd=B.signed(zsample,True,cap+1);ok=np.flatnonzero(sd+allow[k]<=cap*2+1)
    if len(ok):
     g=B.grad(zsample[ok]);coef=g[:,None,:]*sb[ok,:,None];shift=(coef*allD[sid[ok]]).sum((1,2));mats.append(mat3(svm[ok],-coef,sd[ok]+allow[k][ok]-shift,n))
     if k=='humerus':
      sr,old=basePen[k];oi=ok[old[ok]>=targetmax-1.5];g=B.grad(zsample[oi]);coef=g[:,None,:]*sb[oi,:,None];shift=(coef*allD[sid[oi]]).sum((1,2));mats.append(mat3(svm[oi],-coef,sd[oi]+sr[oi]+targetmax-shift,n,tcoef=1))
   vg=volumeGradient(z)[ids];shift=float((vg*dx).sum());vv=vol(z);mats.extend([mat3(vm[ids][None,:],vg[None],np.array([vmax-vv+shift]),n),mat3(vm[ids][None,:],-vg[None],np.array([vv-vmin-shift]),n)])
   for vg0 in guards:mats.extend(vg0.constraints(dx))
   return mats
  # absolute displacement auxiliary variables, positive L1 regularization and smooth transition.
  grid=np.arange(3*n);m0=coo_matrix((np.r_[np.ones(3*n),-np.ones(3*n),-np.ones(6*n)],(np.r_[grid,grid+3*n,grid,grid+3*n],np.r_[grid,grid,grid+3*n,grid+3*n])),shape=(6*n,6*n+1)).tocsr();constant=[(m0,np.zeros(6*n))]
  for k in range(3):
   c=np.zeros((len(Er),2,3));c[:,0,k]=1;c[:,1,k]=-1;tol=np.maximum(.12,.35*L[ei]);constant.extend([mat3(Ervm,c,tol,n),mat3(Ervm,-c,tol,n)])
  obj=np.r_[np.zeros(3*n),np.full(3*n,.015),-100.];bounds=[(-cap/np.sqrt(3),cap/np.sqrt(3))]*(3*n)+[(0,cap/np.sqrt(3))]*(3*n)+[(0,min(1.5,targetmax-.1))]
  cons=constant+constraints(np.zeros((n,3)));selected=None;log=[];print('region',e,rad,'n',n,'samples',len(sid),'max',targetmax,flush=True)
  for it in range(6):
   A=vstack([a for a,b in cons],format='csr');b=np.concatenate([b for a,b in cons]);sol=linprog(obj,A_ub=A,b_ub=b,bounds=bounds,method='highs',options={'time_limit':14})
   if sol.x is None:log.append({'solver':str(sol.message),'it':it});break
   dx=sol.x[:3*n].reshape(-1,3);print('optimum',e,rad,it,sol.x[-1],flush=True)
   for f in [1,.75,.5,.25,.1]:
    z=Y.copy();z[ids]+=f*dx;a,p=evaluate(z,f'{rad}-{it}-{f}');log.append(a)
    if a['pass'] and a['bone']['humerus']['maxAfter']<a['bone']['humerus']['maxBefore']-.005 and (selected is None or a['bone']['humerus']['maxAfter']<selected[0]['bone']['humerus']['maxAfter']):selected=(a,p)
   if selected and it>=3:break
   cons.extend(constraints(dx))
  rec={'radius':rad,'cap':cap,'trials':log,'selected':None}
  if selected:
   a,p=selected;file=OUT/f'{e}-r{rad}.f32';file.write_bytes((p*s).astype('<f4').tobytes());a['sha']=H(file.read_bytes());a['file']=file.name;rec['selected']=a
   if best is None or a['bone']['humerus']['maxAfter']<best['bone']['humerus']['maxAfter']:best=a
  trial.append(rec);print('selected',e,rad,rec['selected'],flush=True)
 rows.append({'elev':e,'baseActualSha':rawBaselineSha,'targetMaxBaseline':pmax,'rows':trial,'best':best});(OUT/'receipt.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'complete':len(rows)==1,'releaseReady':False},indent=2))
