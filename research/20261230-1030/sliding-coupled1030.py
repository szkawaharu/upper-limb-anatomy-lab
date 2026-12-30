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
R=Path('research');D=Path('../../work0800/results');O=Path('../../work0830/results');OUT=Path('../../work1030/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);assert H(L.tobytes())=='1d5b1a0147ed5c18ba65c52c246159f7c326a94a0e1f766b8c2d95926399a936'
labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];q=np.load('../results/serratus-native-repaired-870700.npz');SX=q['restF32'].astype(float)/S;G=q['faces'].astype(int);B=q['positionsF32'];C=q['classes'];nlat=len(L);orig=np.r_[L,B];p=Path('../../work0900/results/material-pixel-guard-7-4-0900.npz');assert H(p.read_bytes())=='0e18cfeef7cff2f91ca9eec65c9201f2c69ba983b712ba88f5e92c258d6735ba';z=np.load(p);raw=orig.copy();raw[z['index']]=z['position'];cur=raw.astype(float)/S;rest=np.r_[X,SX];Ffull=np.r_[F,G+nlat];labs=np.r_[labels,np.full(len(B),10)]
pins=rd('sourceIndex')[rd('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));owners=rd('owners');ambiguous=pins[owners==1];assert len(ambiguous)==38;fixed=set(map(int,pins[owners!=1]))
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());fix=np.r_[np.isin(np.arange(nlat),list(fixed)),C!=0]
target=[];weight=[];large=[]
for k,x,y in [('v59Lat',X,cur[:nlat]),('v58Serratus',SX,cur[nlat:])]:
 z=np.load(O/f'{k}-pin-target-envelope0830.npz');w=np.load(D/f'{k}-stock-map0800.npz');t=(x+w['stockMotion']).astype(float)if k=='v59Lat'else z['target'].astype(float);a=np.clip(1-w['stockWeight']/.12,0,1);a=a*a*(3-2*a)*np.clip((.8-w['distance'])/.4,0,1)
 if k=='v59Lat':a[ambiguous]=1.;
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
print('variant released points',ambiguous[~fix[ambiguous]].tolist(),'retained coincident/fixed',ambiguous[fix[ambiguous]].tolist(),flush=True)
def solve_part(part,lam,iso,mu,steps,mode):
 I=np.flatnonzero(np.isin(labs,[7,8]));mp=np.full(len(rest),-1,int);mp[I]=np.arange(len(I));f=mp[Ffull[np.isin(labs[Ffull],[7,8]).all(1)]];n=len(I);x=rest[I];y=cur[I];pin=fix[I].copy();a=weight[I];tar=target[I];ctr=x.mean(0);Q,ar=basis(x,f);old,sold=measures(x,y,f,Q,ar,ctr);rv=measures(x,x,f,Q,ar,ctr)[0]['volume'];vtarget=old['volume'];far=large[I]
 # Optional strictly diagnostic guard: existing contact-risk source
 # face IDs / baseline clearance are never designated as attachment pins.
 from scipy.ndimage import map_coordinates
 from scipy.spatial.transform import Rotation
 grids=[]
 for bname in ('scapula','humerus'):
  q=np.load(OUT/f'sliding-grid-{bname}-1.51030.npz');grid=q['grid'];lo=q['origin'];step=float(q['step']);rot=Rotation.from_quat(q['rigq']);p0=q['rigp']/S;r0=q['rigr']/S
  hi=lo+(np.array(grid.shape)-1)*step
  grad=np.gradient(grid,step)
  def back(v,rot=rot,p0=p0,r0=r0):return rot.inv().apply(v-p0)+r0
  def eval0(v,grad=False,grid=grid,lo=lo,step=step,back=back):
   q=back(v);c=((q-lo)/step).T
   return map_coordinates(grid,c,order=1,mode='constant',cval=8.)
  def project0(v,baseline,mask,rot=rot,p0=p0,r0=r0,grid=grid,grad=grad,lo=lo,step=step,back=back):
   j=np.flatnonzero(mask);pts=back(v[j]);coords=((pts-lo)/step).T
   d=map_coordinates(grid,coords,order=1,mode='constant',cval=8.);gap=baseline[j]-d;sel=gap>1e-5
   if sel.any():
    jj=j[sel];cc=coords[:,sel];g=np.stack([map_coordinates(gg,cc,order=1,mode='nearest')for gg in grad],1);l=N(g);ok=l>.08;g=g[ok];jj=jj[ok]
    v[jj]+=rot.apply(g/np.maximum(l[ok,None]**2,.3))*np.minimum(gap[sel][ok],3.)[:,None]
  d0=eval0(y);base=np.minimum(d0,.35);b0=back(y);mask=(N(np.maximum(np.maximum(lo-b0,b0-hi),0))<=60)&~pin
  grids.append((eval0,project0,base,mask,bname))
 # Posterior side is a permanent *contact relation for this research
 # hypothesis*, not a new material attachment. Near-projection connected
 # components cannot independently choose opposite bone sides.
 c0=np.load(OUT/'sliding-posterior-chart1030.npz');front=c0['front'];chartMask=c0['mask'].astype(float);step=float(c0['step']);frame=c0['frame'];origin=c0['lo'];ts=c0['TS'];chartRot=Rotation.from_quat(c0['rigq']);chartP=c0['rigp']/S;chartR=c0['rigr']/S
 def chart(v):
  loc=(chartRot.inv().apply(v-chartP)+chartR-ts)@frame;coords=((loc[:,:2]-origin)/step-.5).T[[1,0]]
  valid=map_coordinates(chartMask,coords,order=1,mode='constant',cval=0)>.999999
  h=map_coordinates(front,coords,order=1,mode='constant',cval=0)
  return loc,valid,h
 loc0,valid0,h0=chart(y)
 # A few original source/rig vertices may be slightly behind atlas
 # posterior surface. Allow no additional local deficit from those.
 # Do not infer true attachment or change any fixed point.
 allow=np.where(valid0,np.maximum(h0+.35-loc0[:,2],0),0)
 norm=chartRot.apply(frame[:,2]);cmask0=~pin
 def chart_gap(v):
  loc,valid,h=chart(v);gap=np.maximum(h+.35-loc[:,2]-allow,0)
  # All potentially affected posterior regions. The studied first
  # trial's connected parts span 17.74mm; no arbitrary distant force.
  valid=valid&cmask0&(gap<24.)
  return gap,valid
 def chart_project(v):
  gap,valid=chart_gap(v);v[valid]+=np.minimum(gap[valid],7.)[:,None]*norm
 cMask=np.logical_or.reduce([z[3]for z in grids]);vfirst=orig.copy();qfirst=np.load(OUT/'sliding-combined-first1000.npz');vfirst[qfirst['index']]=qfirst['position'];loc1,valid1,h1=chart(vfirst[I].astype(float)/S);cMask|=(valid0|valid1)&cmask0
 def projection(d):
  v=y+d
  for iteration in range(3):
   for _,project0,base,mask,_ in grids:project0(v,base,mask)
   chart_project(v)
  v[pin]=y[pin];return v-y
 def contacterr(v):
  g,m=chart_gap(v)
  return max(float(g[m].max(initial=0)),max(float(np.max(base[mask]-ev(v[mask]),initial=0))for ev,_,base,mask,_ in grids))
 print('curved and posterior-contact constraints',[(k,int(m.sum()))for _,_,_,m,k in grids],'chart',int(cmask0.sum()),flush=True)
 free=np.flatnonzero(~pin);fi=np.flatnonzero(pin)
 # Area-weighted material energy. Cap pathological conditioning via
 # area-normalized face stiffness and documented slender face weights,
 # not by changing the exact independent shape measurements.
 lengths=N(x[f]-x[f[:,[1,2,0]]]);aspect=lengths.max(1)**2/(2*ar);w=ar*np.minimum(1,80/np.maximum(aspect,1))
 print('part',part,'faces',len(f),'verts',n,'fixed',len(fi),'aspect',np.quantile(aspect,[0,.5,.95,.99,1]),'original',old,flush=True)
 rows=np.repeat(np.arange(len(f)*2),3);cols=np.repeat(f[:,None,:],2,axis=1).ravel();Dg=coo_matrix((Q.ravel(),(rows,cols)),shape=(2*len(f),n)).tocsr();w0=np.repeat(w,2);K=Dg.T@diags(w0)@Dg
 mass=np.bincount(f.ravel(),weights=np.repeat(ar/3,3),minlength=n);mass=np.maximum(mass,1e-6);data=mass*(mu+lam*a);dataTarget=mass[:,None]*(mu*y+lam*a[:,None]*tar)
 # Coupling is relative proximity between distinct source surfaces,
 # not an extra scapular or other bone attachment. The originally fixed
 # proximate sheets 0/9 stay unchanged. Within 7/8 both ends are free.
 qn=np.load(OUT/'sliding-sheet-nearest1030.npz');sel=qn['d']<=2.0;si=qn['i'][sel];sj=qn['j'][sel];ds=qn['d'][sel];i=mp[si];j=mp[sj];assert (i>=0).all();internal=j>=0;ext=~internal;rows=np.r_[np.arange(len(i)),np.arange(len(i))[internal]];cols=np.r_[i,j[internal]];vals=np.r_[np.ones(len(i)),-np.ones(internal.sum())];M=coo_matrix((vals,(rows,cols)),shape=(len(i),n)).tocsr();extV=np.zeros((len(i),3));extV[ext]=cur[sj[ext]]
 oldDelta=cur[si]-cur[sj];oldDist=N(oldDelta);low=np.minimum(.5*ds,oldDist);high=np.maximum(2*ds,oldDist+.025)
 # Higher confidence for smaller source distances. Contact is not a fixed
 # distance: direction may rotate; upper/lower only regularize separation.
 pw=float(sys.argv[7]) if len(sys.argv)>7 else .9
 ew=pw*np.clip((2.25-ds)/1.75,.1,1);print('relative-pairs',len(i),'moving both',int(internal.sum()),'external',int(ext.sum()),'strength',pw,flush=True)
 def rel(v):return M@v-extV
 def relproj(d):
  l=N(d);return d*np.clip(l,low,high)[:,None]/np.maximum(l[:,None],1e-15)
 def pair_metrics(v):
  l=N(rel(v));return {'pairOverUpper':int((l>high+.0001).sum()),'pairBelowLower':int((l<low-.0001).sum()),'maxGapOverBound':float(np.max(l-high,initial=0)),'maxCollapse':float(np.max(low-l,initial=0))}
 pc=np.maximum(mass*.18,.025)*cMask;A=K+diags(data+pc)+M.T@diags(ew)@M;lu=splu(A[free][:,free].tocsc());rhsfix=A[free][:,fi]@y[fi];x0=y.copy();w0q=np.load(OUT/'sliding-combined-first1000.npz');u0=orig.copy();u0[w0q['index']]=w0q['position'];x0=y+projection(u0[I].astype(float)/S-y);x0[pin]=y[pin];last=None;out=[]
 facePart=labs[I[f[:,0]]];fparts=[f[facePart==k]for k in [7,8]];ctrs=[x[np.unique(g)].mean(0)for g in fparts]
 def vols(v):
  z=[]
  for g,c in zip(fparts,ctrs):
   tri=v[g]-c;z.append(float(np.einsum('ij,ij->i',tri[:,0],np.cross(tri[:,1],tri[:,2])).sum()/6))
  return np.array(z)
 vtargets=vols(y)
 def vg(v):
  out=[]
  for f0,c in zip(fparts,ctrs):
   t=v[f0]-c;g=np.zeros_like(v)
   for j0 in range(3):np.add.at(g,f0[:,j0],np.cross(t[:,(j0+1)%3],t[:,(j0+2)%3])/6)
   g[pin]=0;out.append(g)
  return np.array(out)
 start=time.monotonic();dual=np.zeros((len(f),3,2));rho=1.;dualPos=np.zeros_like(x0);posZ=np.zeros_like(x0);dualPair=np.zeros((len(i),3));pairZ=relproj(rel(x0))
 for it in range(steps):
  J=jgrad(x0,f,Q);U,s,V=np.linalg.svd(J+dual,full_matrices=False);p=proj(s,False,iso);Pj=(U*p[:,None,:])@V
  rhs=Dg.T@(w0[:,None]*(Pj-dual).transpose(0,2,1).reshape(-1,3))+dataTarget+pc[:,None]*(y+posZ-dualPos)+M.T@(ew[:,None]*(extV+pairZ-dualPair))
  z=y.copy();z[free]=lu.solve(rhs[free]-rhsfix)
  # Exact first-order equality for signed component volume. A rank-one
  # correction in the same material stiffness metric, all supports fixed.
  g=vg(x0);d=np.zeros_like(g);d[:,free]=np.stack([lu.solve(g0[free])for g0 in g]);den=np.einsum('aij,bij->ab',g,d);wanted=vtargets-vols(x0)-np.einsum('ij,aij->a',z-x0,g);z+=np.einsum('a,aij->ij',np.linalg.solve(den,wanted),d)
  # Damping for nonlinear volume and local projection, not a shape waiver.
  x0=.15*x0+.85*z;x0[pin]=y[pin];dual+=.75*(jgrad(x0,f,Q)-Pj);posZ=projection(x0-y+dualPos);dualPos+=.75*(x0-y-posZ);dualPos[~cMask]=0;dualPos[pin]=0;rr=rel(x0);pairZ=relproj(rr+dualPair);dualPair+=.75*(rr-pairZ)
  if it+1 in [1,3,8,16,32,64,128,256,384,512,steps]:
   v=(x0*S).astype('<f4').astype(float)/S;v[pin]=y[pin];m,s=measures(x,v,f,Q,ar,ctr);bt=(sold[:,0]>2)|(sold[:,1]<.5);bc=(s[:,0]>2)|(s[:,1]<.5);row={'part':part,'mode':mode,'iter':it+1,'lambda':lam,'isotropy':iso,'mu':mu,**m,'volumeRatio':m['volume']/rv,'newDirection':int((bc&~bt).sum()),'removedDirection':int((bt&~bc).sum()),'targetErrorMean':float(N(v[far]-x[far]).mean())if far.any()else None,'targetErrorBefore':float(N(y[far]-x[far]).mean())if far.any()else None,'maxIncrementMm':float(N(v-y).max()),'affected':int(np.any(v!=y,1).sum()),'seconds':time.monotonic()-start,'halfspaceMaxViolationMm':contacterr(v),'positionResidualMm':float(N(x0-y-posZ)[cMask].max(initial=0))}
   print(json.dumps(row),flush=True);out.append(row)
   projected=y+projection(x0-y);projected[pin]=y[pin];whole=raw.copy();whole[I]=(projected*S).astype('<f4');assert np.array_equal(whole[fix],raw[fix]);idx=np.flatnonzero(np.any(whole!=orig,1));p0=OUT/f'sliding-coupled-{part}-{mode}-{lam:g}-{iso:g}-{it+1}1030.npz';np.savez_compressed(p0,index=idx.astype('<u4'),position=whole[idx],latCount=nlat);pm,ps=measures(x,projected,f,Q,ar,ctr);row.update({'file':p0.name,'candidateSHA':H(p0.read_bytes()),'projectedShape':pm,'projectedTargetError':float(N(projected[far]-x[far]).mean())if far.any()else None,'projectedMaxIncrement':float(N(projected-y).max()),'projectedApproxSDFResidual':contacterr(projected),'relativePairs':pair_metrics(projected),'separateComponentVolumeRatio':(vols(projected)/vtargets).tolist()});(OUT/f'sliding-coupled-{part}-{mode}-{lam:g}-{iso:g}1030.json').write_text(json.dumps({'scope':__doc__,'old':old,'rows':out,'releaseReady':False},indent=2))
part=int(sys.argv[1])if len(sys.argv)>1 else 7;lam=float(sys.argv[2])if len(sys.argv)>2 else .003;iso=float(sys.argv[3])if len(sys.argv)>3 else .03;mu=float(sys.argv[4])if len(sys.argv)>4 else .001;steps=int(sys.argv[5])if len(sys.argv)>5 else 32;mode=sys.argv[6]if len(sys.argv)>6 else 'free'
solve_part(part,lam,iso,mu,steps,mode)
