"""Joint, divergence-free compact ambient flow on native lat/serratus
and optional adjacent stock rhomboid major/lower trapezius. Zero at existing
native owners/seams and stock endpoint proxies/near-rest-bone points;
all remaining stock surfaces and 82 actual bones are stationary, with
each compact support outside them. Research static deformation only.
Exact discrete surface contact/shape checks remain independent."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time,ctypes as CT,re
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import lsmr
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
import vtk
from vtk.util.numpy_support import numpy_to_vtk,vtk_to_numpy
exec(Path('../../work0900/results/material-admm0900.py').read_text().split('def solve_part(')[0])
OUT=Path('../../work1000/results');OLD=Path('../../work0900/results')
# exact most recent static guard, with exact prior original pin order.
prior=raw.copy();q=np.load(OLD/'material-pixel-guard-7-4-0900.npz');raw=orig.copy();raw[q['index']]=q['position'];cur=raw.astype(float)/S
name=sys.argv[1]if len(sys.argv)>1 else 'four';spacing=float(sys.argv[2])if len(sys.argv)>2 else 6.;maxrad=float(sys.argv[3])if len(sys.argv)>3 else 24.;reg=float(sys.argv[4])if len(sys.argv)>4 else .04
groups=[];moving=['v58RhomboidMajor','v59TrapLower']if name=='four'else []
# The soft targets use the source-derived nearest feasible envelope (the
# high-displacement trial is not an accepted seed).
q=np.load(OLD/'material-projected-envelope-7-free-0.0015-0-1280900.npz');v=orig.copy();v[q['index']]=q['position'];wanted=v.astype(float)/S-cur
p0=np.load(O/'v58Serratus-pin-target-envelope0830.npz');p1=np.load(D/'v58Serratus-stock-map0800.npz');w=np.clip(1-p1['stockWeight']/.12,0,1);w=w*w*(3-2*w)*np.clip((.8-p1['distance'])/.4,0,1);wanted[nlat:]=(p0['target']-cur[nlat:])*w[:,None]*.22
S0=Path('/tmp/stock-native0700');rr=json.load(open(S0/'receipt.json'));assert rr['allPassed'];pose=next(x for x in rr['poses']if x['angle']==87)
def get(root,f,dtype):
 b=(root/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype)
def poly(v,f):
 p=vtk.vtkPolyData();pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(np.ascontiguousarray(v),deep=True));p.SetPoints(pts);cells=vtk.vtkCellArray();cells.SetData(numpy_to_vtk(np.arange(0,3*(len(f)+1),3,dtype=np.int64),deep=True),numpy_to_vtk(np.ascontiguousarray(f,dtype=np.int64).ravel(),deep=True));p.SetPolys(cells);return p
stock={r['id']:{'v':get(S0,pose['files'][r['id']],'<f4').reshape(-1,3),'f':get(S0/'reference',r['files']['faces'],'<u4').reshape(-1,3),'x':get(S0/'reference',r['files']['rest'],'<f4').reshape(-1,3),'w':get(S0/'reference',r['files']['weights'],'<f4')}for r in rr['source']}
tr=np.load('../../work0730/results/trap87-corrected0730.npz');assert H(tr['position'].tobytes())=='e86b3c2680a03d8dd1de46da3924f89756bc7144c39579d58ea7e33fb21ac70c'
atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};AT=Path('/tmp/atlas0530');bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert len(bones)==82
# Source distance guards for stock additions, not redefining attachment.
def bone(k,posed):
 fn=bones[k];b=(AT/fn).read_bytes();assert H(b)==ids0[fn[:-4]]['sha256'];n=int(np.frombuffer(b,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);v=np.frombuffer(b,dt,count=n,offset=84)['v'].reshape(-1,3).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S]
 if posed:
  r=rig.get(k,identity);v=Rotation.from_quat(r['q']).apply(v-np.asarray(r['rest'])/S)+np.asarray(r['p'])/S
 return v,np.arange(len(v),dtype=np.uint32).reshape(-1,3)
rig=json.load(open('../results/rig-stock86-87.json'))['87'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
def mdist(x,v,f,cap):
 lo=v.min(0);hi=v.max(0);ix=np.flatnonzero(N(np.maximum(np.maximum(lo-x,x-hi),0))<=cap);d=np.full(len(x),np.inf)
 if len(ix):
  p=poly(v,f);loc=vtk.vtkStaticCellLocator();loc.SetDataSet(p);loc.BuildLocator();c=[0.,0.,0.];ci=vtk.reference(0);si=vtk.reference(0);d2=vtk.reference(0.)
  for j in ix:loc.FindClosestPoint(x[j],c,ci,si,d2);d[j]=np.sqrt(float(d2))
 return d
allcur=[cur];allrest=[rest];allfix=[fix];allfaces=[Ffull];off=len(cur);lab=[labs];shapeRows=[];sourcePinStats=[]
for inum,k in enumerate(moving):
 r=stock[k];x=r['x'].astype(float)/S;v=r['v'].astype(float)/S;f=r['f'].astype(int);p=(r['w']==0)|(r['w']==1);before=int(p.sum())
 # Conservative source near-bone restraint on all affectable stock
 # vertices (2 mm rest distance, plus exact stock end weights).
 d=np.full(len(x),np.inf)
 for b in bones:
  vb,fb=bone(b,False);d=np.minimum(d,mdist(x,vb,fb,2.))
 p|=d<2.
 sourcePinStats.append({'muscle':k,'vertices':len(x),'stockEndpointWeight':before,'preservedSourceNearBoneOrEndpoint':int(p.sum())})
 print('stock guards',sourcePinStats[-1],flush=True)
 allcur.append(v);allrest.append(x);allfix.append(p);allfaces.append(f+off);lab.append(np.full(len(x),11+inum));groups.append((k,off,off+len(x),f,r['v']));off+=len(x)
u=np.concatenate(allcur);r0=np.concatenate(allrest);fixed=np.concatenate(allfix);ff=np.concatenate(allfaces);part=np.concatenate(lab)
# exact fixed points for all affected groups
cl=np.load(O/'root-clearance0830.npz');bd=np.maximum(cl['bone'].astype(float)-N(cur-prior.astype(float)/S),0);pd=cKDTree(u[fixed]).query(cur)[0];ma=N(wanted)
eligible=(ma>.6)&~fix&(bd>2.5)&(pd>2.5);ids=np.flatnonzero(eligible);grid=np.floor(cur[ids]/spacing).astype(int);_,inv=np.unique(grid,axis=0,return_inverse=True);score=np.minimum(bd[ids],pd[ids])*(1+np.minimum(ma[ids],20)/10);order=np.lexsort((-score,inv));first=np.r_[True,inv[order][1:]!=inv[order][:-1]];cent=ids[order[first]];centers=cur[cent];rad=.88*np.minimum(np.minimum(bd[cent],pd[cent]),maxrad)
# refine radius against all actual stationary posed muscle surfaces; original
# upper trapezius stock geometry is not an obstacle when replaced by exact
# corrected trap, use corrected geometry only.
for k,x in stock.items():
 if k in ['v59Lat','v58Serratus','v59TrapUpper',*moving]:continue
 d=mdist(centers,x['v'].astype(float)/S,x['f'],float(rad.max()/.88));rad=np.minimum(rad,.88*d)
d=mdist(centers,tr['position'].astype(float)/S,tr['faces'],float(rad.max()/.88));rad=np.minimum(rad,.88*d)
# Independently query each bone against center cloud: avoids relying on
# a particular vertex-nearest previous receipt for distance certificate.
for k in bones:
 vb,fb=bone(k,True);d=mdist(centers,vb,fb,float(rad.max()/.88));rad=np.minimum(rad,.88*d)
keep=rad>2.5;centers=centers[keep];rad=rad[keep];cent=cent[keep];nc=len(rad);print('centers',name,nc,'radius quantile',np.quantile(rad,[0,.1,.5,.9,1]),flush=True)
# Radial curl response matrix. Core translation, shell return flow.
def tensor(x,c,r):
 d=x-c;l=N(d);t=l/r;z=np.clip((t-.4)/.6,0,1);ph=1-z**3*(10-15*z+6*z*z);dp=-30*z*z*(1-z)**2/.6/r;A=(ph+.5*dp*l)[:,None,None]*np.eye(3)-(.5*dp/np.maximum(l,1e-30))[:,None,None]*d[:,:,None]*d[:,None,:];return A
"""Greedy mutually disjoint compact curl supports. Each 3D field coefficient
is projected into source-metric linearized constraints for every incident
edge/face and then backtracked against independent exact F32 shape. The
combined flow is analytic shared, incompressible in continuous space; exact
discrete intersection and surface volumes remain separate audits."""
from scipy.sparse import csr_matrix
v0=u.copy();Q,ar=basis(r0,ff);U,sig,Vt=np.linalg.svd(jgrad(v0,ff,Q),full_matrices=False);a0=sig[:,0]*sig[:,1];g0=np.einsum('fd,fk,fkj->fjd',U[:,:,0],Vt[:,0,:],Q);g1=np.einsum('fd,fk,fkj->fjd',U[:,:,1],Vt[:,1,:],Q);ga=sig[:,1,None,None]*g0+sig[:,0,None,None]*g1
E=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);LE=N(r0[E[:,1]]-r0[E[:,0]]);vE=v0[E[:,1]]-v0[E[:,0]];llen=N(vE);er=llen/LE;ge=vE/np.maximum(llen[:,None],1e-30)/LE[:,None];gE=np.stack([-ge,ge],1)
oldbad=(sig[:,0]>2)|(sig[:,1]<.5);oldarea=(a0<.5)|(a0>2);oldedge=(er<.5)|(er>2)
# exact owner/fixed arrays across all co-moving meshes
rawall=(u*S).astype('<f4');assert np.array_equal(rawall[:len(cur)],raw)
tri=r0[ff];va=N(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]))/6;mass=np.maximum(np.bincount(ff.ravel(),weights=np.repeat(va,3),minlength=len(u)),1e-6);weight=mass*np.r_[.15+np.clip(ma/4,0,2),np.full(len(u)-len(cur),.25)];tar=np.r_[wanted,np.zeros((len(u)-len(cur),3))]
# source-manifold local adjacency indices
incF=coo_matrix((np.ones(ff.size),(ff.ravel(),np.repeat(np.arange(len(ff)),3))),shape=(len(u),len(ff))).tocsr()
incE=coo_matrix((np.ones(E.size),(E.ravel(),np.repeat(np.arange(len(E)),2))),shape=(len(u),len(E))).tocsr()
tree=cKDTree(u);candidate=[]
def normv(x):return np.linalg.norm(x)
for j,(c,r)in enumerate(zip(centers,rad)):
 ii=np.asarray(tree.query_ball_point(c,r),int);A=tensor(u[ii],c,r);w=weight[ii];H0=np.einsum('nij,nik,n->jk',A,A,w)+np.eye(3)*.1;rhs=np.einsum('nij,ni,n->j',A,tar[ii],w);a=np.linalg.solve(H0,rhs);score=float(rhs@a);candidate.append((score,j,a,ii))
# Prioritize source-target alignment, optionally visual witness neighborhood
# via large score; stable deterministic tie by center ID.
candidate.sort(key=lambda z:(-z[0],z[1]))
fp=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS');ip=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS')
lib=CT.CDLL(str((OUT/'halfspace-project1000.so').resolve()));projfn=lib.project;projfn.argtypes=[fp,ip,ip,CT.c_int,fp,fp,fp];projfn.restype=CT.c_int
flowlib=CT.CDLL(str((OUT/'shared-curl-grid1000.so').resolve()));integ=flowlib.integrate;integ.argtypes=[fp,CT.c_int,fp,fp,fp,ip,ip,CT.c_int,CT.c_double,fp];integ.restype=None
def step(ii,j,a,amp,steps=24):
 x=np.ascontiguousarray(u[ii]);out=np.empty_like(x);integ(x,len(ii),np.ascontiguousarray(centers[j:j+1]),np.ascontiguousarray(rad[j:j+1]),np.ascontiguousarray(a.reshape(1,3)),np.arange(len(ii)+1,dtype=np.int32),np.zeros(len(ii),np.int32),steps,amp,out);return out
def incident(M,x):
 return np.unique(np.concatenate([M.indices[M.indptr[i]:M.indptr[i+1]] for i in x])) if len(x)else np.empty(0,int)
locked=np.zeros(len(ff),bool);lockEdge=np.zeros(len(E),bool);chosen=[];records=[];zall=rawall.copy();cap=float(sys.argv[5])if len(sys.argv)>5 else 2.;limit=int(sys.argv[6])if len(sys.argv)>6 else 800
start=time.monotonic();skips={'spatial':0,'face':0,'noFeasible':0,'badShape':0,'noGain':0}
for no,(score,j,at,ii) in enumerate(candidate):
 if no>=limit:break
 if any(normv(centers[j]-centers[k])<rad[j]+rad[k]+.0001 for k,_ in chosen):skips['spatial']+=1;continue
 fi=incident(incF,ii);ei=incident(incE,ii)
 if locked[fi].any()or lockEdge[ei].any():skips['face']+=1;continue
 # Include incident vertices outside support as exactly zero velocity.
 fs=ff[fi];es=E[ei];fi0=np.unique(np.r_[fs.ravel(),es.ravel()]);mapping=np.full(len(u),-1,int);mapping[fi0]=np.arange(len(fi0));ii0=mapping[ii];A=np.zeros((len(fi0),3,3));A[ii0]=tensor(u[ii],centers[j],rad[j]);Fj=mapping[fs];Ej=mapping[es]
 d0=np.einsum('fjd,fjda->fa',g0[fi],A[Fj]);d1=np.einsum('fjd,fjda->fa',g1[fi],A[Fj]);da=np.einsum('fjd,fjda->fa',ga[fi],A[Fj]);de=np.einsum('ejd,ejda->ea',gE[ei],A[Ej])
 # Constraints are derived in physical coefficient mm; zero feasible.
 # Reserve strict when possible, but no outward step at near-bound faces.
 def rows(d,s):
  lo=np.minimum(0.,.5003-s);hi=np.maximum(0.,1.9997-s);return np.r_[d,-d],np.r_[lo,-hi]
 p=[];b=[]
 for d,s in [(d0,sig[fi,0]),(d1,sig[fi,1]),(da,a0[fi]),(de,er[ei])]:
  h,g=rows(d,s);p.append(h);b.append(g)
 p=np.concatenate(p);b=np.concatenate(b);nn=N(p);good=nn>1e-11;p=p[good]/nn[good,None];b=b[good]/nn[good]
 # Avoid expensive projection of far planes that cannot bound cap.
 p=np.r_[p,np.eye(3),-np.eye(3)];b=np.r_[b,np.full(6,-cap)];relevant=b>=-cap*np.sqrt(3);p=p[relevant];b=b[relevant]
 a=at*min(1,cap/max(normv(at),1e-20));a=np.ascontiguousarray(a.reshape(1,3));out=np.zeros_like(a);fallback=projfn(a,np.array([0],np.int32),np.array([0,len(b)],np.int32),1,np.ascontiguousarray(p),np.ascontiguousarray(b),out);a=out[0];margin=float(np.min(p@a-b,initial=0))
 if normv(a)<1e-5:skips['noFeasible']+=1;continue
 if margin< -2e-8:raise RuntimeError(margin)
 # Exact source metric recomputation on affected faces/edges; old bad
 # direction/stock shape is reported, not declared acceptable.
 baseLocal=u[fi0].copy();accepted=False
 for amp in [1.,.5,.25,.125,.0625,.03125]:
  v=step(ii,j,a,amp);rawv=(v*S).astype('<f4');local=baseLocal.copy();local[ii0]=rawv.astype(float)/S
  ss=np.linalg.svd(np.einsum('fkc,fcd->fdk',Q[fi],local[Fj]),compute_uv=False);ar1=ss[:,0]*ss[:,1];er1=N(local[Ej[:,1]]-local[Ej[:,0]])/LE[ei];bd=(ss[:,0]>2)|(ss[:,1]<.5);ba=(ar1<.5)|(ar1>2);be=(er1<.5)|(er1>2)
  newD=int((bd&~oldbad[fi]).sum());newA=int((ba&~oldarea[fi]).sum());newE=int((be&~oldedge[ei]).sum())
  if newD or newA or newE:continue
  delta=rawv.astype(float)/S-u[ii];gain=float(np.sum(weight[ii]*(np.sum(tar[ii]**2,1)-np.sum((tar[ii]-delta)**2,1))))
  if gain<=1e-6:continue
  # integration accuracy from independently higher step count and reverse
  # path; analytic flow no local-volume proof for chord mesh.
  fine=step(ii,j,a,amp,48);err=float(N(fine-v).max());back=step(ii,j,a,amp,48) # same forward deterministic, reverse below
  if err>2e-5:continue
  # use existing base F32 and preserve every fixed vertex exactly.
  assert not fixed[ii].any();zall[ii]=rawv;locked[fi]=True;lockEdge[ei]=True;chosen.append((j,a*amp));rec={'center':int(j),'radiusMm':float(rad[j]),'amp':amp,'coefMm':(a*amp).tolist(),'targetGain':gain,'maxMoveMm':float(N(delta).max()),'removedDirection':int((oldbad[fi]&~bd).sum()),'removedArea':int((oldarea[fi]&~ba).sum()),'removedEdge':int((oldedge[ei]&~be).sum()),'affectedVertices':len(ii),'affectedFaces':len(fi),'integration24vs48Mm':err,'constraintMargin':margin};records.append(rec);accepted=True;break
 if not accepted:skips['badShape']+=1
 if no%25==0 or accepted and len(chosen)%10==0:print('progress',no,len(chosen),skips,'gain',sum(r['targetGain']for r in records),'sec',time.monotonic()-start,flush=True)
 if len(chosen)>=90:break
z=zall.astype(float)/S;assert np.array_equal(zall[fixed],rawall[fixed]);s1=np.linalg.svd(jgrad(z,ff,Q),compute_uv=False);area1=s1[:,0]*s1[:,1];e1=N(z[E[:,1]]-z[E[:,0]])/LE;bd=(s1[:,0]>2)|(s1[:,1]<.5);ba=(area1<.5)|(area1>2);be=(e1<.5)|(e1>2);rec={'chosen':len(chosen),'skips':skips,'maxMoveMm':float(N(z-u).max()),'newDirection':int((bd&~oldbad).sum()),'removedDirection':int((oldbad&~bd).sum()),'newArea':int((ba&~oldarea).sum()),'newEdge':int((be&~oldedge).sum()),'nativeDirection':int(bd[:len(Ffull)].sum()),'nativeArea':int(ba[:len(Ffull)].sum()),'nativeEdgeBad':int(be[np.all(E<len(cur),1)].sum()),'targetGain':sum(r['targetGain']for r in records),'rootTargetErrorBeforeMm':float(N(tar[:len(cur)][ma>3]).mean()),'rootTargetErrorAfterMm':float(N((tar[:len(cur)]-(z[:len(cur)]-cur))[ma>3]).mean()),'groups':[]}
for k,a,b,f,v in groups:
 rec['groups'].append({'muscle':k,'changed':int(np.any(zall[a:b]!=v,1).sum()),'maxMoveMm':float(N(z[a:b]-u[a:b]).max())})
# actual component volume ratio: unsigned source area shape and signed
# surface volume diagnostic for stock open surfaces, not material volume.
for k in np.unique(part):
 f=ff[(part[ff]==k).all(1)];v0c=r0[np.unique(f)].mean(0)
 def vol(v):
  t=v[f]-v0c;return np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6
 a=vol(r0);b=vol(u);c=vol(z);rec['groups'].append({'part':int(k),'sourceVolume':float(a),'priorRatio':float(b/a)if abs(a)>1e-10 else None,'candidateRatio':float(c/a)if abs(a)>1e-10 else None})
print('RESULT',json.dumps(rec),flush=True)
j=np.flatnonzero(np.any(zall[:len(cur)]!=orig,1));p=OUT/f'shared-curl-local-{name}-{spacing:g}-{cap:g}1000.npz';extras={k:zall[a:b]for k,a,b,f,v in groups};np.savez_compressed(p,index=j.astype('<u4'),position=zall[:len(cur)][j],latCount=nlat,**extras);rec['file']=p.name;rec['sha']=H(p.read_bytes());(OUT/f'shared-curl-local-{name}-{spacing:g}-{cap:g}1000.json').write_text(json.dumps({'scope':'Disjoint compact shared curl support, exact F32 shape audit only, no contact or clinical acceptance.','result':rec,'centers':records,'pinStats':sourcePinStats,'releaseReady':False},indent=2))
np.savez_compressed(OUT/f'shared-curl-local-{name}-{spacing:g}-{cap:g}-field1000.npz',centers=centers[[k for k,a in chosen]],radii=rad[[k for k,a in chosen]],coef=np.array([a for k,a in chosen]))
