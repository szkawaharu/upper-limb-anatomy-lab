"""Source-metric projective deformation of the two native meshes at static 87°.
Unlike edge-only ARAP, project each full 3x2 surface/material deformation
gradient by singular-value and area constraints. Soft feasible source
target, exact original owner pins and seams, linearized signed surface
volume. This is research; independent contact, visual, and continuous
verification is required before adopting any shape."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time
from scipy.sparse import coo_matrix,diags,csr_matrix
from scipy.optimize import least_squares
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
 z=np.load(O/f'{k}-pin-target-envelope0830.npz');w=np.load(D/f'{k}-stock-map0800.npz');t=z['target'].astype(float);a=np.clip(1-w['stockWeight']/.12,0,1);a=a*a*(3-2*a)*np.clip((.8-w['distance'])/.4,0,1)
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
 t=1+(s-1)*(1-iso);t=np.clip(t,.505,1.995)
 # Preserve orientation: positive singular values; product clamp by
 # scaling both without violating individual bounds, then one remaining.
 p=t[:,0]*t[:,1];corr=np.sqrt(np.clip(p,.505,1.995)/p);t=np.clip(t*corr[:,None],.505,1.995);p=t[:,0]*t[:,1]
 bad=p<.505;t[bad,0]=np.maximum(t[bad,0],.505/t[bad,1]);bad=p>1.995;t[bad,1]=np.minimum(t[bad,1],1.995/t[bad,0])
 # Near regularizer may use an optional inward reserve on already-bad faces,
 # but never widen existing acceptance bands.
 return t
"""Candidate-local full directional repair using exact analytic derivatives.
Only altered source vertices in a small ring are free. All original owner
pins/seams remain exact; unchanged other components retain original bytes."""
part=int(sys.argv[1]);name=sys.argv[2];candidate=OUT/name;p=np.load(candidate);Z=orig.copy();Z[p['index']]=p['position'];v=Z.astype(float)/S
I=np.flatnonzero(labs==part);mapping=np.full(len(rest),-1,int);mapping[I]=np.arange(len(I));f=mapping[Ffull[(labs[Ffull]==part).all(1)]];x=rest[I];y=v[I];y0=cur[I];pin=fix[I]|~np.any(y!=y0,1);Q,ar=basis(x,f);ctr=x.mean(0);rv=measures(x,x,f,Q,ar,ctr)[0]['volume'];mv0,q0=measures(x,y,f,Q,ar,ctr);base,sbase=measures(x,y0,f,Q,ar,ctr);dir0=(q0[:,0]>2)|(q0[:,1]<.5);oldBad=(sbase[:,0]>2)|(sbase[:,1]<.5)
print('before',mv0,'base',base,flush=True)
e=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);le=N(x[e[:,1]]-x[e[:,0]]);er=N(y[e[:,1]]-y[e[:,0]])/le;area=N(np.cross(y[f[:,1]]-y[f[:,0]],y[f[:,2]]-y[f[:,0]]))/(2*ar)
seed=np.unique(np.r_[f[(dir0&~oldBad)|(area<.5)|(area>2)].ravel(),e[(er<.5)|(er>2)].ravel()]);allrows=[]
for radius in [1,2,3]:
 s0=seed.copy()
 for i in range(radius):s0=np.unique(np.r_[s0,e[np.isin(e,s0).any(1)].ravel()])
 ids=s0[~pin[s0]];nd=3*len(ids);mi=np.full(len(x),-1,int);mi[ids]=np.arange(len(ids));fi=np.flatnonzero(np.isin(f,ids).any(1));ei=np.flatnonzero(np.isin(e,ids).any(1));ff=f[fi];ee=e[ei];q=Q[fi];lowDir=np.where(oldBad[fi]&(q0[fi,1]<.5),np.minimum(.5012,sbase[fi,1]),.5012);highDir=np.where(oldBad[fi]&(q0[fi,0]>2),np.maximum(1.9988,sbase[fi,0]),1.9988);ar0=ar[fi];le0=le[ei];print('support',radius,len(ids),'faces',len(fi),'edges',len(ei),flush=True)
 if not len(ids):continue
 def calc(d):
  z=y.copy();z[ids]+=d.reshape(-1,3);J=jgrad(z,ff,q);U,s,V=np.linalg.svd(J,full_matrices=False);u=z[ee[:,1]]-z[ee[:,0]];ln=N(u);eR=ln/le0;area=s[:,0]*s[:,1];return z,U,s,V,u,ln,eR,area
 def clamp(a,l,h):return np.minimum(a-l,0)+np.maximum(a-h,0)
 def fun(d):
  z,U,s,V,u,ln,er,A=calc(d);return np.r_[np.maximum(s[:,0]-highDir,0),np.minimum(s[:,1]-lowDir,0),clamp(A,.5012,1.9988),clamp(er,.5012,1.9988),d*.005]
 def jac(d):
  z,U,s,V,u,ln,er,A=calc(d);n=len(ff);m=len(ee);g0=np.einsum('fd,fk,fkj->fjd',U[:,:,0],V[:,0,:],q);g1=np.einsum('fd,fk,fkj->fjd',U[:,:,1],V[:,1,:],q);ga=s[:,1,None,None]*g0+s[:,0,None,None]*g1;ge=u/np.maximum(ln[:,None],1e-30)/le0[:,None];rs=[];cs=[];vs=[]
  def app(a,g,off):
   good=mi[a]>=0;idx=np.flatnonzero(good)
   for j in range(3):rs.extend((idx+off).tolist());cs.extend((mi[a[good]]*3+j).tolist());vs.extend(g[good,j].tolist())
  for j in range(3):
   app(ff[:,j],g0[:,j]*(s[:,0]>highDir)[:,None],0);app(ff[:,j],g1[:,j]*(s[:,1]<lowDir)[:,None],n);app(ff[:,j],ga[:,j]*((A<.5012)|(A>1.9988))[:,None],2*n)
  ge*=((er<.5012)|(er>1.9988))[:,None];app(ee[:,0],-ge,3*n);app(ee[:,1],ge,3*n);rs.extend(range(3*n+m,3*n+m+nd));cs.extend(range(nd));vs.extend([.005]*nd)
  return csr_matrix((vs,(rs,cs)),shape=(3*n+m+nd,nd))
 d=np.zeros(nd)
 for bound in [.03,.10,.25]:
  fit=least_squares(fun,np.clip(d,-bound,bound),jac=jac,bounds=(-bound,bound),max_nfev=150,ftol=1e-10,gtol=1e-10,xtol=1e-10);d=fit.x;z=y.copy();z[ids]+=d.reshape(-1,3);z=(z*S).astype('<f4').astype(float)/S;assert np.array_equal(z[pin],y[pin]);met,s=measures(x,z,f,Q,ar,ctr);bd=(s[:,0]>2)|(s[:,1]<.5);row={'part':part,'support':len(ids),'radius':radius,'boundMm':bound,**met,'volumeRatio':met['volume']/rv,'newDirection':int((bd&~oldBad).sum()),'removedDirection':int((oldBad&~bd).sum()),'maxLocalMoveMm':float(N(z-y).max()),'maxIncrementMm':float(N(z-y0).max())};print(json.dumps(row),flush=True);allrows.append(row)
  if met['edgeBad']==met['areaBad']==row['newDirection']==0 and .95<=met['volume']/rv<=1.05:break
 else:continue
 break
whole=Z.copy();whole[I]=(z*S).astype('<f4');assert np.array_equal(whole[fix],raw[fix]);idx=np.flatnonzero(np.any(whole!=orig,1));out=OUT/('relative-repaired-'+name);np.savez_compressed(out,index=idx.astype('<u4'),position=whole[idx],latCount=nlat);row.update({'file':out.name,'candidateSHA':H(out.read_bytes())});(OUT/('relative-repaired-'+name.removesuffix('.npz')+'.json')).write_text(json.dumps({'scope':__doc__,'before':mv0,'rows':allrows,'releaseReady':False},indent=2))
