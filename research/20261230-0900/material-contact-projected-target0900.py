"""Source-metric projective deformation of the two native meshes at static 87°.
Unlike edge-only ARAP, project each full 3x2 surface/material deformation
gradient by singular-value and area constraints. Soft feasible source
target, exact original owner pins and seams, linearized signed surface
volume. This is research; independent contact, visual, and continuous
verification is required before adopting any shape."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');OUT=Path('../../work0900/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);assert H(L.tobytes())=='1d5b1a0147ed5c18ba65c52c246159f7c326a94a0e1f766b8c2d95926399a936'
labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load('../results/serratus-native-repaired-870700.npz');SX=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];C=q['classes'];nlat=len(L);orig=np.r_[L,B];p=D/'localarap-risk-revert-40800.npz';assert H(p.read_bytes())=='e11253d16540794582ad4796a6ebcdc70c24bae61c07a7890eca9ff2f2c774f7';z=np.load(p);raw=orig.copy();raw[z['index']]=z['position'];cur=raw.astype(float)/S;rest=np.r_[X,SX];Ffull=np.r_[F,G+nlat];labs=np.r_[labels,np.full(len(B),10)]
pins=rd('sourceIndex')[rd('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(map(int,pins))
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());fix=np.r_[np.isin(np.arange(nlat),list(fixed)),C!=0]
target=[];weight=[];large=[]
for k,x,y in [('v59Lat',X,cur[:nlat]),('v58Serratus',SX,cur[nlat:])]:
 z=np.load(OUT/'nearest-pin-target-lat70900.npz' if k=='v59Lat' else O/f'{k}-pin-target-envelope0830.npz');w=np.load(D/f'{k}-stock-map0800.npz');t=z['target'].astype(float);a=np.clip(1-w['stockWeight']/.12,0,1);a=a*a*(3-2*a)*np.clip((.8-w['distance'])/.4,0,1)
 target.append(y+(t-y)*a[:,None]);weight.append(a);large.append(w['stockZero']&(N(y-x)>30))
target=np.concatenate(target);weight=np.concatenate(weight);large=np.concatenate(large)
def basis(x,f):
 t=x[f];a=t[:,1]-t[:,0];b=t[:,2]-t[:,0];l=N(a);u=a/np.maximum(l[:,None],1e-30);c=np.einsum('ij,ij->i',b,u);h=N(np.cross(a,b))/np.maximum(l,1e-30);assert l.min()>1e-8 and h.min()>1e-8
 # coefficients: gradient along source orthonormal in-plane axes.
 Q=np.stack([np.c_[-1/l,1/l,np.zeros(len(f))],np.c_[(c/l-1)/h,-c/(l*h),1/h]],axis=1)
 ar=l*h/2;return Q,ar
def jgrad(v,f,Q):
 return np.einsum('fkc,fcd->fdk',Q,v[f])
def measures(x,y,f,Q,ar,ctr):
 t=x[f];u=y[f];edge=N(u-u[:,[1,2,0]])/N(t-t[:,[1,2,0]]);area=N(np.cross(u[:,1]-u[:,0],u[:,2]-u[:,0]))/(ar*2);s=np.linalg.svd(jgrad(y,f,Q),compute_uv=False)
 v=y[f]-ctr;vol=float(np.einsum('ij,ij->i',v[:,0],np.cross(v[:,1],v[:,2])).sum()/6)
 return {'edgeBad':int(((edge<.5)|(edge>2)).sum()),'areaBad':int(((area<.5)|(area>2)).sum()),'directionBad':int(((s[:,0]>2)|(s[:,1]<.5)).sum()),'maxStretch':float(s[:,0].max()),'minStretch':float(s[:,1].min()),'volume':vol},s
def proj(s,near,iso):
 # Uniform area product cap/min in addition to singular spectrum ceiling.
 t=1+(s-1)*(1-iso);t=np.clip(t,.515,1.985)
 # Preserve orientation: positive singular values; product clamp by
 # scaling both without violating individual bounds, then one remaining.
 p=t[:,0]*t[:,1];corr=np.sqrt(np.clip(p,.515,1.985)/p);t=np.clip(t*corr[:,None],.515,1.985);p=t[:,0]*t[:,1]
 bad=p<.515;t[bad,0]=np.maximum(t[bad,0],.515/t[bad,1]);bad=p>1.985;t[bad,1]=np.minimum(t[bad,1],1.985/t[bad,0])
 # Near regularizer may use an optional inward reserve on already-bad faces,
 # but never widen existing acceptance bands.
 return t
def solve_part(part,lam,iso,mu,steps,mode):
 I=np.flatnonzero(labs==part);mp=np.full(len(rest),-1,int);mp[I]=np.arange(len(I));f=mp[Ffull[(labs[Ffull]==part).all(1)]];n=len(I);x=rest[I];y=cur[I];pin=fix[I].copy();a=weight[I];tar=target[I];ctr=x.mean(0);Q,ar=basis(x,f);old,sold=measures(x,y,f,Q,ar,ctr);rv=measures(x,x,f,Q,ar,ctr)[0]['volume'];vtarget=old['volume'];far=large[I]
 # Optional strictly diagnostic guard: existing contact-risk source
 # face IDs / baseline clearance are never designated as attachment pins.
 if mode=='guard':
  c=np.load(OUT/f'material-constraints-{part}0900.npz');pin|=np.isin(I,c['hold'])
  ix=mp[c['index']];normal=c['normal'];bound=c['bound'];assert (ix>=0).all()
  # Sort row constraints into vertex-disjoint batches for Dykstra.
  order=np.argsort(ix,kind='stable');ix=ix[order];normal=normal[order];bound=bound[order];unique,sta,cnt=np.unique(ix,return_index=True,return_counts=True);rank=np.arange(len(ix))-np.repeat(sta,cnt);groups=[np.flatnonzero(rank==j)for j in range(int(cnt.max(initial=0)))]
  cMask=np.zeros(n,bool);cMask[ix]=True;print('positional halfspaces',len(ix),'nodes',len(unique),'max rows per node',len(groups),flush=True)
  import ctypes as C
  lib=C.CDLL(str((OUT/'halfspace-project0900.so').resolve()));fn=lib.project;fp=np.ctypeslib.ndpointer(np.float64,flags='C_CONTIGUOUS');ip=np.ctypeslib.ndpointer(np.int32,flags='C_CONTIGUOUS');fn.argtypes=[fp,ip,ip,C.c_int,fp,fp,fp];fn.restype=C.c_int
  vi=np.ascontiguousarray(unique,dtype=np.int32);off=np.ascontiguousarray(np.r_[sta,len(ix)],dtype=np.int32);normal=np.ascontiguousarray(normal);bound=np.ascontiguousarray(bound)
  def projection(d):
   d=np.ascontiguousarray(d);q=d.copy();fallback=fn(d,vi,off,len(vi),normal,bound,q);q[pin]=0;return q

 else:raise ValueError('requires contact constraints')
 # Project the *desired source target itself* into baseline obstacle and
 # exact prior separating-plane halfspaces before solving full material
 # constraints. Tangential target directions survive; impossible demands
 # do not drive the global solve. This is an approximate research target.
 delta=tar-y;delta*=np.minimum(1,20/np.maximum(N(delta),1e-30))[:,None];delta=projection(delta);tar=y+delta;print('projected target max',float(N(delta).max()),'mean',float(N(delta).mean()),'halfspace residual',float(np.max(bound-np.einsum('ij,ij->i',delta[ix],normal),initial=0)),flush=True)
 free=np.flatnonzero(~pin);fi=np.flatnonzero(pin)
 # Area-weighted material energy. Cap pathological conditioning via
 # area-normalized face stiffness and documented slender face weights,
 # not by changing the exact independent shape measurements.
 lengths=N(x[f]-x[f[:,[1,2,0]]]);aspect=lengths.max(1)**2/(2*ar);w=ar*np.minimum(1,80/np.maximum(aspect,1))
 print('part',part,'faces',len(f),'verts',n,'fixed',len(fi),'aspect',np.quantile(aspect,[0,.5,.95,.99,1]),'original',old,flush=True)
 rows=np.repeat(np.arange(len(f)*2),3);cols=np.repeat(f[:,None,:],2,axis=1).ravel();Dg=coo_matrix((Q.ravel(),(rows,cols)),shape=(2*len(f),n)).tocsr();w0=np.repeat(w,2);K=Dg.T@diags(w0)@Dg
 mass=np.bincount(f.ravel(),weights=np.repeat(ar/3,3),minlength=n);mass=np.maximum(mass,1e-6);data=mass*(mu+lam*a);dataTarget=mass[:,None]*(mu*y+lam*a[:,None]*tar)
 # Prior-relative upper/lower full material directions. Absolute
 # existing edge and area numeric bands remain mandatory.
 ldir=np.minimum(sold,.505);hdir=np.maximum(sold,1.995);a0=sold.prod(1);la0=np.minimum(a0,.505);ha0=np.maximum(a0,1.995)
 def relative_proj(s):
  t=(s+2*np.clip(s,.515,1.985))/3;t=np.clip(t,ldir,hdir);p=t.prod(1);corr=np.sqrt(np.clip(p,la0,ha0)/np.maximum(p,1e-20));t=np.clip(t*corr[:,None],ldir,hdir)
  p=t.prod(1);low=p<la0;t[low,0]=np.minimum(hdir[low,0],np.maximum(t[low,0],la0[low]/t[low,1]));p=t.prod(1);low=p<la0;t[low,1]=np.minimum(hdir[low,1],np.maximum(t[low,1],la0[low]/t[low,0]));high=t.prod(1)>ha0;t[high,1]=np.maximum(ldir[high,1],np.minimum(t[high,1],ha0[high]/t[high,0]));high=t.prod(1)>ha0;t[high,0]=np.maximum(ldir[high,0],np.minimum(t[high,0],ha0[high]/t[high,1]));return t
 e=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),1),axis=0);ia,ib=e.T;le=N(x[ia]-x[ib]);baseEdge=N(y[ia]-y[ib])/le;elo=np.minimum(.505,baseEdge);ehi=np.maximum(1.995,baseEdge);Br=coo_matrix((np.r_[1/le,-1/le],(np.r_[np.arange(len(e)),np.arange(len(e))],np.r_[ia,ib])),shape=(len(e),n)).tocsr();ew=.4*(mass[ia]+mass[ib])*.5;K=K+Br.T@diags(ew)@Br
 pc=np.maximum(mass*.8,.1)*cMask;A=K+diags(data+pc);lu=splu(A[free][:,free].tocsc());rhsfix=A[free][:,fi]@y[fi];x0=y.copy();last=None;out=[]
 def volume(v):
  tri=v[f]-ctr;return float(np.einsum('ij,ij->i',tri[:,0],np.cross(tri[:,1],tri[:,2])).sum()/6)
 def vg(v):
  t=v[f]-ctr;g=np.zeros_like(v)
  for j in range(3):np.add.at(g,f[:,j],np.cross(t[:,(j+1)%3],t[:,(j+2)%3])/6)
  g[pin]=0;return g
 start=time.monotonic();dual=np.zeros((len(f),3,2));rho=1.;dualPos=np.zeros_like(x0);posZ=np.zeros_like(x0);dualE=np.zeros((len(e),3))
 for it in range(steps):
  J=jgrad(x0,f,Q);U,s,V=np.linalg.svd(J+dual,full_matrices=False);p=relative_proj(s);Pj=(U*p[:,None,:])@V;E0=Br@x0+dualE;en=N(E0);EP=E0*(np.clip(en,elo,ehi)/np.maximum(en,1e-30))[:,None]
  rhs=Dg.T@(w0[:,None]*(Pj-dual).transpose(0,2,1).reshape(-1,3))+dataTarget+pc[:,None]*(y+posZ-dualPos)+Br.T@(ew[:,None]*(EP-dualE))
  z=y.copy();z[free]=lu.solve(rhs[free]-rhsfix)
  # Exact first-order equality for signed component volume. A rank-one
  # correction in the same material stiffness metric, all supports fixed.
  g=vg(x0);d=np.zeros_like(z);d[free]=lu.solve(g[free]);den=float((d*g).sum());wanted=vtarget-volume(x0)-float(((z-x0)*g).sum());z+=d*wanted/max(den,1e-20)
  # Damping for nonlinear volume and local projection, not a shape waiver.
  x0=.15*x0+.85*z;x0[pin]=y[pin];dual+=.75*(jgrad(x0,f,Q)-Pj);dualE+=.75*(Br@x0-EP);posZ=projection(x0-y+dualPos);dualPos+=.75*(x0-y-posZ);dualPos[~cMask]=0;dualPos[pin]=0
  if it+1 in [1,3,8,16,32,64,128,256,steps]:
   v=(x0*S).astype('<f4').astype(float)/S;v[pin]=y[pin];m,s=measures(x,v,f,Q,ar,ctr);bt=(sold[:,0]>2)|(sold[:,1]<.5);bc=(s[:,0]>2)|(s[:,1]<.5);row={'part':part,'mode':mode,'iter':it+1,'lambda':lam,'isotropy':iso,'mu':mu,**m,'volumeRatio':m['volume']/rv,'newDirection':int((bc&~bt).sum()),'removedDirection':int((bt&~bc).sum()),'targetErrorMean':float(N(v[far]-x[far]).mean())if far.any()else None,'targetErrorBefore':float(N(y[far]-x[far]).mean())if far.any()else None,'maxIncrementMm':float(N(v-y).max()),'affected':int(np.any(v!=y,1).sum()),'seconds':time.monotonic()-start,'halfspaceMaxViolationMm':float(np.max(bound-np.einsum('ij,ij->i',(v-y)[ix],normal),initial=0)),'positionResidualMm':float(N(x0-y-posZ)[cMask].max(initial=0))}
   print(json.dumps(row),flush=True);out.append(row)
   whole=raw.copy();whole[I]=(v*S).astype('<f4');assert np.array_equal(whole[fix],raw[fix]);idx=np.flatnonzero(np.any(whole!=orig,1));p0=OUT/f'material-contact-projected-target-{part}-{mode}-{lam:g}-{iso:g}-{it+1}0900.npz';np.savez_compressed(p0,index=idx.astype('<u4'),position=whole[idx],latCount=nlat);row.update({'file':p0.name,'candidateSHA':H(p0.read_bytes())});(OUT/f'material-contact-projected-target-{part}-{mode}-{lam:g}-{iso:g}0900.json').write_text(json.dumps({'scope':__doc__,'old':old,'rows':out,'releaseReady':False},indent=2))
part=int(sys.argv[1])if len(sys.argv)>1 else 7;lam=float(sys.argv[2])if len(sys.argv)>2 else .003;iso=float(sys.argv[3])if len(sys.argv)>3 else .03;mu=float(sys.argv[4])if len(sys.argv)>4 else .001;steps=int(sys.argv[5])if len(sys.argv)>5 else 32;mode=sys.argv[6]if len(sys.argv)>6 else 'free'
solve_part(part,lam,iso,mu,steps,mode)
