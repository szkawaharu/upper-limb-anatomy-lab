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
# weighted native and extra stock field targets. Non-native target is zero
# as a soft stabilizer, not a stationary geometry constraint.
tri=r0[ff];ar=N(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]))/2;mass=np.maximum(np.bincount(ff.ravel(),weights=np.repeat(ar/3,3),minlength=len(u)),1e-5);w0=np.r_[.1+np.clip(ma/5,0,2),np.full(len(u)-len(cur),.15)];w0*=np.sqrt(mass);w0[fixed]=0
tar=np.r_[wanted,np.zeros((len(u)-len(cur),3))];tree=cKDTree(u);rs=[];cs=[];vs=[];pairlist=[]
for j,(c,r) in enumerate(zip(centers,rad)):
 ii=np.array(tree.query_ball_point(c,r),int);assert not fixed[ii].any();A=tensor(u[ii],c,r);row=(ii[:,None,None]*3+np.arange(3)[None,:,None]+np.zeros((1,1,3),int));col=(j*3+np.arange(3)[None,None,:]+np.zeros((len(ii),3,1),int));rs.extend(row.ravel());cs.extend(col.ravel());vs.extend((A*w0[ii,None,None]).ravel())
M=coo_matrix((vs,(rs,cs)),shape=(len(u)*3,nc*3)).tocsr()
# Use a conservative velocity bound over 4mm cells: ||v|| <= 2||a||
# per support for this compact radial taper, check analytic derivative
# upper bound (max |phi+r phi'/2|, phi) <=2. Salience overlaps per cell.
h=4.;org=np.floor((centers-rad[:,None]).min(0)/h)*h;top=np.ceil((centers+rad[:,None]).max(0)/h)*h;sh=np.round((top-org)/h).astype(int)+1;lo=np.floor((centers-rad[:,None]-org)/h).astype(int);hi=np.ceil((centers+rad[:,None]-org)/h).astype(int)
a=[];b=[]
for j in range(nc):
 ar0=np.meshgrid(*[np.arange(lo[j,k],hi[j,k]+1)for k in range(3)],indexing='ij');x=np.ravel_multi_index(tuple(t.ravel()for t in ar0),sh);a.extend(x);b.extend(np.full(len(x),j))
K=coo_matrix((np.ones(len(a)),(a,b)),shape=(int(np.prod(sh)),nc)).tocsr();
# Avoid impractically global candidate-list radius: construct a bound per
# per-step maximum physical path displacement using scaled coefficients.
lib=CT.CDLL(str((OUT/'shared-curl-grid1000.so').resolve()));fn=lib.grid_integrate;fp=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS');ip=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS');fn.argtypes=[fp,CT.c_int,fp,fp,fp,fp,CT.c_double,ip,ip,ip,CT.c_int,CT.c_double,fp];fn.restype=None
shape=np.ascontiguousarray(sh,dtype=np.int32);starts=np.ascontiguousarray(K.indptr,dtype=np.int32);idsGrid=np.ascontiguousarray(K.indices,dtype=np.int32)
def integrate(p,coef,amp,steps):
 out=np.empty_like(p);fn(np.ascontiguousarray(p),len(p),np.ascontiguousarray(centers),np.ascontiguousarray(rad),np.ascontiguousarray(coef),np.ascontiguousarray(org),h,shape,starts,idsGrid,steps,amp,out);return out,float((K@(2.5*N(coef))).max())*abs(amp)
# Convex trust step in curl coefficient space with source-metric directional
# edge, area and full in-plane singular-value derivatives. No relaxation
# of original acceptance: base out-of-band rows are nonworsening, and exact
# F32 shape is audited independently after each candidate flow integration.
from scipy.sparse import vstack,eye
from scipy.sparse.linalg import splu
V=diags(np.repeat(np.divide(1.,w0,out=np.zeros_like(w0),where=w0>0),3))@M
Q,ar=basis(r0,ff);J=jgrad(u,ff,Q);U,sig,Rt=np.linalg.svd(J,full_matrices=False);e=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);length=N(r0[e[:,1]]-r0[e[:,0]]);vec=u[e[:,1]]-u[e[:,0]];ed=N(vec)/length;area=sig[:,0]*sig[:,1]
g0=np.einsum('fd,fk,fkj->fjd',U[:,:,0],Rt[:,0,:],Q);g1=np.einsum('fd,fk,fkj->fjd',U[:,:,1],Rt[:,1,:],Q);ga=sig[:,1,None,None]*g0+sig[:,0,None,None]*g1;ge=vec/np.maximum(N(vec)[:,None],1e-30)/length[:,None]
oldbad=(sig[:,0]>2)|(sig[:,1]<.5);ebad=(ed<.5)|(ed>2);abad=(area<.5)|(area>2)
# Select and preserve any material direction near band boundary / outside.
# Include any new violation from later nonlinear evaluations.
masks=[(sig[:,0]>1.85)|(sig[:,0]<.60),(sig[:,1]<.65)|(sig[:,1]>1.85),(area<.62)|(area>1.8),(ed<.62)|(ed>1.8)]
allm=[sig[:,0],sig[:,1],area,ed];gr=[g0,g1,ga,np.stack([-ge,ge],1)];verts=[ff,ff,ff,e]
# Only faces/edges with at least one vertex affected by a compact support.
affected=(np.diff(V.indptr.reshape(-1,3) if False else V.indptr)>0).reshape(-1,3).any(1)
masks=[m&affected[f].any(1)for m,f in zip(masks,verts)]
targetCap=float(sys.argv[5])if len(sys.argv)>5 else 2.;tc=tar*np.minimum(1.,targetCap/np.maximum(N(tar),1e-20))[:,None];rhs=M.T@(tc*w0[:,None]).ravel();P=M.T@M+diags(np.full(nc*3,2.**2));c=np.zeros(nc*3);rows=[]
# Normalize constraint rows by their coefficient sensitivity, with weights
# capped to avoid singular sliver over-conditioning. Constraint slack is
# never discarded; rows with no possible movement are left unchanged.
def setup():
 Krows=[];L=[];H=[]
 for m,metric,d,f0 in zip(masks,allm,gr,verts):
  ii=np.flatnonzero(m);f=f0[ii];der=d[ii];k=len(f);v0=metric[ii];nr=len(ii)
  rs=np.broadcast_to(np.arange(nr)[:,None,None],der.shape).ravel();cs=(f[:,:,None]*3+np.arange(3)[None,None,:]).ravel();D=coo_matrix((der.ravel(),(rs,cs)),shape=(nr,len(u)*3)).tocsr();B=(D@V).tocsr();norm=np.sqrt(np.asarray(B.multiply(B).sum(1)).ravel());keep=norm>1e-12;B=B[keep];v0=v0[keep];norm=norm[keep]
  # For exact previous boundary, ask for inward derivative if possible;
  # zero remains feasible and no prior failing direction may worsen.
  lo=np.minimum(0.,.5005-v0);hi=np.maximum(0.,1.9995-v0)
  # Add modest slack on upper/lower end near but strictly inside.
  scale=1/np.maximum(norm,.05);Krows.append(diags(scale)@B);L.extend(lo*scale);H.extend(hi*scale)
 # Coefficient box trust bounds; one common field, not per-mesh independent.
 Krows.append(eye(nc*3,format='csr'));L.extend(np.full(nc*3,-.7));H.extend(np.full(nc*3,.7))
 return vstack(Krows,format='csr'),np.asarray(L),np.asarray(H)
def solve(A,l,h,x0,rho,steps):
 T=P+rho*(A.T@A);st=time.monotonic();lu=splu(T.tocsc());print('factor',A.shape,'nnz',A.nnz,'matrix',T.nnz,'sec',time.monotonic()-st,flush=True);z=np.clip(A@x0,l,h);dual=np.zeros_like(z);x=x0.copy()
 for i in range(steps):
  x=lu.solve(rhs+rho*(A.T@(z-dual)));ax=A@x;z0=z;z=np.clip(ax+dual,l,h);dual+=ax-z
  if i+1 in [1,16,64,128,256,steps]:print('qp iter',i+1,'residual',float(np.max(abs(ax-z))),'dual',float(np.max(abs(z-z0))),'fit',float(N(M@x-(tc*w0[:,None]).ravel())),flush=True)
 return x
def test(c,amp):
 z,b=integrate(u,c.reshape(-1,3),amp,24);vf=(z*S).astype('<f4');assert np.array_equal(vf[fixed],(u[fixed]*S).astype('<f4'));val=vf.astype(float)/S
 q=np.linalg.svd(jgrad(val,ff,Q),compute_uv=False);a=q[:,0]*q[:,1];ed1=N(val[e[:,1]]-val[e[:,0]])/length;bad=(q[:,0]>2)|(q[:,1]<.5);bv=(a<.5)|(a>2);ev=(ed1<.5)|(ed1>2)
 added=bad&~oldbad;na=bv&~abad;ne=ev&~ebad
 r={'amp':amp,'maxMoveMm':float(N(val-u).max()),'rootTargetErrorBeforeMm':float(N(tar[:len(cur)][ma>3]).mean()),'rootTargetErrorAfterMm':float(N((tar[:len(cur)]-(val[:len(cur)]-cur))[ma>3]).mean()),'newDirection':int(added.sum()),'removedDirection':int((oldbad&~bad).sum()),'newArea':int(na.sum()),'newEdge':int(ne.sum()),'nativeDirection':int(bad[:len(Ffull)].sum()),'nativeArea':int(bv[:len(Ffull)].sum()),'nativeEdgeBad':int(ev[np.all(e<len(cur),1)].sum())}
 return val,vf,r,[added,added,na,ne]
for cycle in range(4):
 A,l,h0=setup();print('cycle',cycle,'selected',[int(m.sum())for m in masks],flush=True)
 c=solve(A,l,h0,c,4.,192)
 for amp in [1.,.5,.25]:
  val,vf,r,zmask=test(c,amp);r['cycle']=cycle;print('eval',json.dumps(r),flush=True);j=np.flatnonzero(np.any(vf[:len(cur)]!=orig,1));p=OUT/f'shared-curl-qp-{name}-{targetCap:g}-{cycle}-{amp:g}1000.npz';extras={k:vf[a:b]for k,a,b,f,v in groups};np.savez_compressed(p,index=j.astype('<u4'),position=vf[:len(cur)][j],latCount=nlat,**extras);r['file']=p.name;r['sha']=H(p.read_bytes());rows.append(r)
  if r['newDirection']==r['newArea']==r['newEdge']==0:break
 else:
  # Additional violations from the strongest full trial are introduced in
  # the constraint set; extra reserve around exact trouble spots.
  for j,m in enumerate(zmask):masks[j]|=m
  continue
 break
(OUT/f'shared-curl-qp-{name}-{targetCap:g}1000.json').write_text(json.dumps({'scope':'Compact joint curl QP with linearized shape constraints and independent nonlinear knot check; no contact or clinical acceptance.','trials':rows,'releaseReady':False},indent=2))
np.savez_compressed(OUT/f'shared-curl-qp-{name}-{targetCap:g}-field1000.npz',centers=centers,radii=rad,coef=c.reshape(-1,3))
