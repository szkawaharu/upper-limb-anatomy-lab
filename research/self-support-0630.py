"""Independent adjacent-muscle separating-support and contact/local-volume diagnostic, exact stage2 starting state; not accepted geometry."""
from pathlib import Path as P
import numpy as np,json,hashlib,time
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,vstack,diags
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

from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
D=P('research');O=P('test-results/v077-self-support-0630');O.mkdir(parents=True,exist_ok=True)
N=top;V=N['positionsMm'];F=N['faces'].astype(int);mapping=N['clusterIndices']
tetBytes=P(sys.argv[2]).read_bytes();assert H(tetBytes)=='135518ba25cc636f83b0b141118ea4cd0e384ab1683b371c254fc80b6184d24b'
tz=zipfile.ZipFile(io.BytesIO(tetBytes));n=np.load(io.BytesIO(tz.read(next(x for x in tz.namelist()if x.endswith('volume20-tets.npz')))))
W=n['nodesMm'];T=n['elements'].astype(int);I=n['tetBoundaryIndices'].astype(int);idx=n['sourceBoundaryIndices'].astype(int);assert np.max(np.linalg.norm(W[I]-V[idx],axis=1))<1e-7
vm=np.full(len(V),-1,int);vm[idx]=np.arange(len(idx));G=vm[F[(vm[F]>=0).all(1)]]
e=101;pose=next(x for x in R['source']if x['elev']==e);p=next(x for x in pose['rows']if x['id']=='v60DeltPost');wb=get(p['weights']['file'].rsplit('/',1)[-1]);assert H(wb)==p['weights']['sha'];w=np.frombuffer(wb,'<f4')[mapping];pin=(w==0)|(w==1);assert pin.sum()==561
Y=np.frombuffer(b,'<f4').reshape(-1,3).astype(float)/s;target=Y[idx];V0=V[idx];fixed=I[pin[idx]];fixedTarget=target[pin[idx]]
# Restore best prior single-discretization pair-aware exact candidate and interior.
az=P(sys.argv[3]).read_bytes();assert H(az)=='dafbb3ccb207569c8e2f90526af38bc00160b4e9665d86c108ada56a8f1a9cf2';zz=zipfile.ZipFile(io.BytesIO(az))
rc=json.loads(zz.read(next(x for x in zz.namelist()if x.endswith('receipt.json'))));assert rc['complete'];row=rc['rows'][-1]
cb=zz.read(next(x for x in zz.namelist()if x.endswith(row['candidateFile'])));ib=zz.read(next(x for x in zz.namelist()if x.endswith('101-kv85.0-interior.npz')))
assert H(cb)==row['candidateSha'] and row['fixedRawExact'] and row['extentNonworse']
seed=np.load(io.BytesIO(ib))['nodesMm'];assert seed.shape==W.shape and np.array_equal(seed[I],np.frombuffer(cb,'<f4').reshape(-1,3).astype(float)[idx]/s)
norm=lambda x:np.linalg.norm(x,axis=-1)
def grad(X):return np.stack([X[T[:,i]]-X[T[:,0]]for i in [1,2,3]],axis=2)
E0=grad(W);d0=np.linalg.det(E0);inv=np.linalg.inv(E0);vol=abs(d0)/6;g=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
def deform(X):return np.einsum('tki,tkl->til',X[T],g)
def ratio(X):return np.linalg.det(grad(X))/d0
def volume(X):
 Z=X-X.mean(0);return float(np.einsum('ij,ij->i',Z[G[:,0]],np.cross(Z[G[:,1]],Z[G[:,2]])).sum()/6)
def area(X):return norm(np.cross(X[G[:,1]]-X[G[:,0]],X[G[:,2]]-X[G[:,0]]))
baseArea=area(V0);edges=np.unique(np.sort(G[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);baseLen=norm(V0[edges[:,1]]-V0[edges[:,0]])
def stats(X):
 J=ratio(X);P0=X[I];a=area(P0)/np.maximum(baseArea,1e-20);ee=norm(P0[edges[:,1]]-P0[edges[:,0]])/baseLen
 near=(w[idx]<.2);rms=norm(P0-target);Q=np.array(pose['meta']['pv']).reshape(4,4);t=np.c_[P0*s,np.ones(len(P0))]@Q;px=(.5+.5*t[:,0]/t[:,3])*pose['meta']['camera']['w']
 return dict(minJ=float(J.min()),maxJ=float(J.max()),nonpositive=int((J<=0).sum()),outsideCount=int(((J<.95)|(J>1.05)).sum()),volumeBadFrac=float(vol[(J<.95)|(J>1.05)].sum()/vol.sum()),logJrms=float(np.sqrt(np.average(np.log(np.maximum(J,1e-12))**2,weights=vol))),surfaceBad=int(((a<.5)|(a>2)).sum()),edgeBad=int(((ee<.5)|(ee>2)).sum()),totalVolumeRatio=volume(P0)/volume(V0),rmsToLinear=float(np.sqrt(np.mean(rms*rms))),originRms=float(np.sqrt(np.mean(rms[near]**2)))if near.any()else None,extentPx=float(px.min()))

from scipy.optimize import minimize
# Mathematical harmonic interior of the actual raw linear boundary.
X0=W.copy();X0[I]=target;inside=np.setdiff1d(np.arange(len(W)),I)
X0[inside]=splu(K[inside][:,inside].tocsc()).solve(-K[inside][:,I]@target)
assert np.array_equal(X0[I],target)
# Preserve actual fixed insertion and actual projected outer shoulder contour.
meta=pose['meta'];Q=np.array(meta['pv']).reshape(4,4);tt=np.c_[target*s,np.ones(len(target))]@Q;px=(.5+.5*tt[:,0]/tt[:,3])*meta['camera']['w'];tip=px<=px.min()+8
# Exact source attachment vertices remain fixed. For the visible free contour,
# use the actual orthographic camera-right coordinate as a hard half-space;
# do not freeze all tip points (63 tets were inverted with all four vertices
# artificially frozen by the old visual mask).
fixedTarget=X0[fixed].copy();free=np.setdiff1d(np.arange(len(W)),fixed)
ax=Q[:3,0];ax=ax/np.linalg.norm(ax);ay=Q[:3,1];ay=ay-ax*(ax@ay);ay/=np.linalg.norm(ay);az=np.cross(ax,ay);U=np.stack([ax,ay,az],axis=1)
assert np.max(abs(U.T@U-np.eye(3)))<1e-10
minRight=float((target@ax).min());print('camera basis',ax,'minRight',minRight,flush=True)
surfW=np.zeros(len(V0));np.add.at(surfW,G.ravel(),np.repeat(baseArea/6,3));surfW*=1+2*(1-w[idx])**4;soft=.1*surfW
F0=deform(X0);J0=ratio(X0);base=stats(X0);print('base',base,'fixed',len(fixed),'tip',int(tip.sum()),flush=True)
pre=np.sqrt(np.maximum(K.diagonal()[free]+.1,.1));bounds0=np.full(len(W),8.);bounds0[I]=4.;isBoundary=np.zeros(len(W),bool);isBoundary[I]=True;bounds=[]
for k,i in enumerate(free):
 for j in range(3):
  lo=-float(bounds0[i]*pre[k]);hi=float(bounds0[i]*pre[k])
  if j==0 and isBoundary[i]:lo=max(lo,float((minRight-X0[i]@ax)*pre[k])-1e-10)
  bounds.append((lo,hi))
wv=np.maximum(vol,np.median(vol)*.07);rows=[];z=((seed[free]-X0[free])@U*pre[:,None]).ravel();t0=time.time()
def unpack(z):
 X=X0.copy();X[free]+=(z.reshape(-1,3)/pre[:,None])@U.T;X[fixed]=fixedTarget;return X

bones={k:Bone(fn,pose['meta']['bones'][k])for k,fn in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
Ee=np.unique(np.sort(G[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);nn=len(V0);sid=np.r_[np.c_[np.arange(nn),np.arange(nn),np.arange(nn)],np.c_[Ee,Ee[:,0]],G];bar=np.r_[np.c_[np.ones(nn),np.zeros((nn,2))],np.c_[np.full((len(Ee),2),.5),np.zeros(len(Ee))],np.full((len(G),3),1/3)]
sample=lambda x:(x[sid]*bar[:,:,None]).sum(1);restSample=sample(V0)
restPen={k:np.maximum(-b.signed(restSample,False),0) for k,b in bones.items()}
baseContact={}
for k,b in bones.items():
 t=np.maximum(-b.signed(sample(target)),0)-restPen[k];baseContact[k]={'countOver.1':int((t>.1).sum()),'maxAddedMm':float(t.max())}
def makePlanes(X):
 p0=sample(X[I]);out=[]
 for k,b in bones.items():
  sd=b.signed(p0,True,6.0);allow=.1+restPen[k];sel=np.flatnonzero(sd+allow<=4.5)
  g=b.grad(p0[sel]);out.append((sid[sel],bar[sel],p0[sel],g,sd[sel]+allow[sel]))
 return out
def contactReport(X):
 Z=sample(X[I]);out={}
 for k,b in bones.items():
  d=np.maximum(-b.signed(Z),0)-restPen[k];out[k]={'countOver.1':int((d>.1).sum()),'maxAddedMm':float(d.max()),'base':baseContact[k]}
 return out
# Fixed stock surfaces: use full actual exported geometry, exact hashes and
# separating axes of prior linear surface. Diagnostic, not pair certification.
def array(row,key,dtype,cols):
 x=row[key];a=get(x['file'].rsplit('/',1)[-1]);assert H(a)==x['sha'];return np.frombuffer(a,dtype).reshape(-1,cols)
others=[]
for p in pose['rows']:
 if p['id']=='v60DeltPost':continue
 if not any(key in p['id'].lower() for key in ('deltmid','traplower')):continue
 Vb=array(p,'positions','<f4',3).astype(float)/s;Fb=array(p,'faces','<u4',3).astype(int);B=Vb[Fb];centre=B.mean(1);rad=np.max(norm(B-centre[:,None]),axis=1)
 others.append((p['id'],B,centre,rad,cKDTree(centre)))
assert len(others)==2,[p['id'] for p in pose['rows']]
def sat(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B
 na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);cross=np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3)
 axes=np.concatenate([na[:,None],nb[:,None],cross],1);ln=norm(axes);axes/=np.maximum(ln[:,:,None],1e-30)
 pa=np.einsum('nvi,nki->nkv',A,axes);pb=np.einsum('nvi,nki->nkv',B,axes)
 ga=pa.min(2)-pb.max(2);gb=pb.min(2)-pa.max(2);gap=np.maximum(ga,gb);gap[ln<1e-10]=-np.inf;ix=gap.argmax(1);ii=np.arange(len(A));u=axes[ii,ix]*(np.where(ga[ii,ix]>=gb[ii,ix],1,-1)[:,None])
 return gap[ii,ix],u
# Known self crossings and shared-vertex cases from independent exact static audit.
from itertools import combinations
selfRows=[]
def un(v):return v/max(norm(v),1e-30)
for i,j in [(16421,16427),(16421,16941),(25653,25657)]:
 aa=vm[F[i]];bb=vm[F[j]];assert min(aa.min(),bb.min())>=0 and not np.intersect1d(aa,bb).size
 gg,nn=sat(target[aa][None],target[bb][None]);gap0=float(gg[0]);n=nn[0];assert gap0>1e-8
 for a in aa:
  for b in bb:selfRows.append((a,b,n,min(.01,gap0*.4)))
for i,j in [(15837,16427),(16421,16940),(25653,25658),(25654,25657)]:
 aa=vm[F[i]];bb=vm[F[j]];S=np.intersect1d(aa,bb);assert len(S)==1 and min(aa.min(),bb.min())>=0;p=int(S[0]);aa=np.setdiff1d(aa,[p]);bb=np.setdiff1d(bb,[p])
 rr=np.r_[target[p]-target[aa],target[bb]-target[p]];u=np.array([un(x)for x in rr]);nn=[*u,u.sum(0)]+[u[a]+u[b]for a,b in combinations(range(4),2)];nn.extend([z*np.cross(u[b]-u[a],u[c]-u[a])for a,b,c in combinations(range(4),3)for z in [-1,1]]);nn=np.array([un(x)for x in nn]);gg=(rr@nn.T).min(0);k=int(gg.argmax());gap0=float(gg[k]);n=nn[k];assert gap0>1e-8
 for a in aa:selfRows.append((p,a,n,min(.01,gap0*.4)))
 for b in bb:selfRows.append((b,p,n,min(.01,gap0*.4)))
selfA=np.array([r[0]for r in selfRows]);selfB=np.array([r[1]for r in selfRows]);selfN=np.array([r[2]for r in selfRows]);selfL=np.array([r[3]for r in selfRows])
carry=np.load(io.BytesIO(zz.read(next(x for x in zz.namelist()if x.endswith('supports.npz')))));carryP=carry['vertices'];carryN=carry['normals'];carryL=carry['offset']
print('self support rows',len(selfRows),'carried external supports',len(carryP),flush=True)
def selfReport(X):
 q=np.einsum('ij,ij->i',X[I][selfA]-X[I][selfB],selfN)-selfL;return {'violated':int((q<0).sum()),'maximumGapShortfall':float(np.maximum(-q,0).max())}

support={}
def pairReport(X,collect):
 A=X[I][G];ac=A.mean(1);ar=np.max(norm(A-ac[:,None]),axis=1);out={}
 for name,B,bc,br,tree in others:
  lists=tree.query_ball_point(ac,ar+br.max()+.35)
  ids=np.repeat(np.arange(len(A)),[len(v)for v in lists]);js=np.concatenate([np.asarray(v,dtype=int)for v in lists]);ok=norm(ac[ids]-bc[js])<=ar[ids]+br[js]+.35;ids=ids[ok];js=js[ok]
  cnt=inter=new=near=0
  for i in range(0,len(ids),12000):
   ii=ids[i:i+12000];jj=js[i:i+12000];a=A[ii];bb=B[jj];ok=((a.min(1)<=bb.max(1)+.35)&(bb.min(1)<=a.max(1)+.35)).all(1);ii=ii[ok];jj=jj[ok];a=a[ok];bb=bb[ok];cnt+=len(ii)
   if not len(ii):continue
   gap,unused=sat(a,bb);old,axis=sat(target[G[ii]],bb);hit=gap<=1e-7;inter+=int(hit.sum());new+=int((hit&(old>1e-6)).sum());sel=(gap<.25)&(old>1e-6);near+=int(sel.sum())
   if collect:
    for x,y,n,g in zip(ii[sel],jj[sel],axis[sel],old[sel]):
     key=(name,int(x),int(y));support[key]=(G[x],n,float(np.max(B[y]@n)+min(.02,.5*g)))
  out[name]={'aabbPairs':cnt,'nonseparatedSat':inter,'newFromSeparatedLinear':new,'nearNew':near}
 return out
def supports():
 if not support:return np.empty((0,3),int),np.empty((0,3)),np.empty(0)
 v=list(support.values());return np.r_[carryP,np.stack([x[0]for x in v])],np.r_[carryN,np.stack([x[1]for x in v])],np.r_[carryL,np.array([x[2]for x in v])]
print('baseline pairs',pairReport(X0,True),'seed pairs',pairReport(seed,True),'supports',len(support),flush=True)
def objective(z,kv,ki,kc,kpair,ks,planes,S):
 X=unpack(z);A=deform(X);u,v,w=[A[:,:,k]for k in range(3)];co=np.stack([np.cross(v,w),np.cross(w,u),np.cross(u,v)],axis=2);J=np.einsum('ij,ij->i',u,co[:,:,0]);d=J-1;dcl=np.clip(d,-2,2);hub=np.where(abs(d)<=2,.5*d*d,2*(abs(d)-1));inv=np.minimum(J-.05,0);D=A-F0
 total=np.sum(vol*J)/np.sum(vol);val=.04*np.sum(vol*np.einsum('tij,tij->t',D,D))+np.sum(wv*(kv*hub+.5*ki*inv*inv))+10*np.sum(vol)*(total-1)**2
 dJ=wv*(kv*dcl+ki*inv)+20*vol*(total-1);dA=.08*vol[:,None,None]*D+dJ[:,None,None]*co
 dz=np.einsum('tij,tkj->tki',dA,g);gradient=np.zeros_like(X);np.add.at(gradient,T.ravel(),dz.reshape(-1,3))
 delta=X[I]-target;val+=.5*np.sum(soft*np.einsum('ij,ij->i',delta,delta));gradient[I]+=soft[:,None]*delta
 for sv,bv,p0,gapG,d0 in planes:
  Z=(X[I][sv]*bv[:,:,None]).sum(1);q=d0+np.einsum('ij,ij->i',Z-p0,gapG);bad=np.minimum(q,0);val+=.5*kc*float(bad@bad);vgrad=(kc*bad)[:,None]*gapG
  gg=np.zeros_like(target);np.add.at(gg,sv.ravel(),(vgrad[:,None,:]*bv[:,:,None]).reshape(-1,3));gradient[I]+=gg
 # Independent source-area/edge penalties preserve natural local sheet structure.
 P0=X[I];U0=P0[G[:,1]]-P0[G[:,0]];V0c=P0[G[:,2]]-P0[G[:,0]];cr=np.cross(U0,V0c);aa=norm(cr);ar=aa/np.maximum(baseArea,1e-20);badA=ar-np.clip(ar,.5,2);ww=np.maximum(baseArea,.02)
 val+=.5*ks*float(np.sum(ww*badA*badA));na=cr/np.maximum(aa[:,None],1e-20);g1=np.cross(V0c,na)/np.maximum(baseArea[:,None],1e-20);g2a=np.cross(na,U0)/np.maximum(baseArea[:,None],1e-20);ga=np.stack([-g1-g2a,g1,g2a],1)*(ks*ww*badA)[:,None,None]
 gg=np.zeros_like(target);np.add.at(gg,G.ravel(),ga.reshape(-1,3))
 de=P0[edges[:,1]]-P0[edges[:,0]];le=norm(de);er=le/baseLen;badE=er-np.clip(er,.5,2);ve=np.maximum(baseLen,.02);val+=.5*ks*np.sum(ve*badE*badE);ge=(ks*ve*badE/baseLen/np.maximum(le,1e-20))[:,None]*de
 np.add.at(gg,edges[:,0],-ge);np.add.at(gg,edges[:,1],ge);gradient[I]+=gg
 # Exact baseline self-separation rays, including common-vertex signed sides.
 selfgap=np.einsum('ij,ij->i',X[I][selfA]-X[I][selfB],selfN)-selfL;badSelf=np.minimum(selfgap,0);val+=.5*kpair*float(badSelf@badSelf);dg=(kpair*badSelf)[:,None]*selfN;gg=np.zeros_like(target);np.add.at(gg,selfA,dg);np.add.at(gg,selfB,-dg);gradient[I]+=gg
 # Separate new adjacent-muscle pairs by prior actual separating support planes.
 pp,nn,lim=S
 if len(pp):
  q=np.einsum('nvi,ni->nv',X[I][pp],nn)-lim[:,None];bad=np.minimum(q,0);val+=.5*kpair*float(np.sum(bad*bad));gg=np.zeros_like(target);np.add.at(gg,pp.ravel(),(kpair*bad[:,:,None]*nn[:,None,:]).reshape(-1,3));gradient[I]+=gg
 return float(val),((gradient[free]@U)/pre[:,None]).ravel()
for kv,ki,kc,kpair,ks in [(85.,12000.,300.,6000.,70.),(90.,15000.,500.,8000.,100.),(100.,18000.,800.,10000.,150.)]:
 planes=makePlanes(unpack(z))
 r=minimize(objective,z,args=(kv,ki,kc,kpair,ks,planes,supports()),method='L-BFGS-B',jac=True,bounds=bounds,options={'maxiter':300,'maxls':30,'ftol':1e-10,'gtol':1e-4,'maxcor':12})
 X=unpack(r.x);z=r.x;row=stats(X);row['sampleContact']=contactReport(X);row['pairSat']=pairReport(X,True);row['supportCount']=len(support);row['selfSupports']=selfReport(X);row.update(kv=kv,ki=ki,kc=kc,kpair=kpair,ks=ks,iterations=int(r.nit),success=bool(r.success),message=str(r.message),seconds=time.time()-t0,energy=float(r.fun))
 print(row,flush=True)
 # Exact Float32 boundary comparison and local volume re-evaluation.
 Y32=(X[I]*s).astype('<f4');Y32[pin[idx]]=(target*s).astype('<f4')[pin[idx]];X[I]=Y32.astype(float)/s;row['quantized']=stats(X);row['quantizedContact']=contactReport(X);row['quantizedPairs']=pairReport(X,False);row['quantizedSelfSupports']=selfReport(X);full=(Y*s).astype('<f4');full[idx]=Y32;file=O/f'101-kv{kv}.f32';file.write_bytes(full.tobytes());row['candidateSha']=H(file.read_bytes());row['candidateFile']=file.name;row['fixedRawExact']=bool(np.array_equal(Y32[pin[idx]],(target*s).astype('<f4')[pin[idx]]));row['trueMinExtentPx']=float((((np.c_[full.astype(float),np.ones(len(full))]@Q)[:,0]/(np.c_[full.astype(float),np.ones(len(full))]@Q)[:,3])*.5+.5).min()*meta['camera']['w']);row['baseExtentPx']=float(px.min());row['extentNonworse']=bool(row['trueMinExtentPx']>=row['baseExtentPx']-1e-4);np.savez_compressed(O/f'101-kv{kv}-interior.npz',nodesMm=X);rows.append(row)
 np.savez_compressed(O/'supports.npz',vertices=supports()[0],normals=supports()[1],offset=supports()[2]);
 (O/'receipt.json').write_text(json.dumps({'scope':'Mathematical bounded local untangling of actual linear target; no release or clinical claim','base':base,'rows':rows,'complete':len(rows)==3,'releaseReady':False},indent=2))
