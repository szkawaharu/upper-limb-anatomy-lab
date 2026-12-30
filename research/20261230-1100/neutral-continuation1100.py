"""Separate fixed and sliding research hypotheses from exact original
low control angles. Same source mesh, 70 shared seam pairs, and original
839 trunk/humerus ownership; only the 38 ambiguous scapular restraints
differ. Source-proximity relative metric is not anatomical attachment.
No contact, continuum, device or clinical acceptance is implied."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
R=Path('research');OUT=Path('../../work1100/results');P=Path('/tmp/native-lat-field0200');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda x:np.linalg.norm(x,axis=-1);m=json.load(open(P/'manifest.json'))
def rd(k):
 a=m['files'][k];b=(P/a['file']).read_bytes();assert H(b)==a['sha256'];return np.frombuffer(b,dtype=a['dtype']).reshape(a['shape'])
X=rd('sourceFloat32').astype(float)/S;F=rd('faces').astype(int);labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];idx=rd('sourceIndex');pins=idx[rd('pins')];owners=rd('owners');assert len(pins)==877 and (owners==1).sum()==38
sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'))['coincidentSourceCoordinates'];a=np.flatnonzero(labels==0)[sup['0']];b=np.flatnonzero(labels==9)[sup['9']];d,j=cKDTree(X[b]).query(X[a]);assert len(a)==70 and d.max()==0 and len(np.unique(j))==70;root=np.arange(len(X));root[b[j]]=a;assert not np.isin(pins,b).any()
active=np.isin(labels,[0,7,8,9]);I=np.flatnonzero(active&(root==np.arange(len(X))));mp=np.full(len(X),-1,int);mp[I]=np.arange(len(I));mp[active]=mp[root[active]];assert (mp[active]>=0).all();n=len(I);x=X[I];f0=F[active[F].all(1)];f=mp[f0];assert (f>=0).all();assert np.all(np.diff(np.sort(f,axis=1),axis=1)>0)
def basis(x,f):
 t=x[f];a=t[:,1]-t[:,0];b=t[:,2]-t[:,0];l=N(a);u=a/l[:,None];c=np.einsum('ij,ij->i',b,u);h=N(np.cross(a,b))/l;assert l.min()>1e-8 and h.min()>1e-8
 return np.stack([np.c_[-1/l,1/l,np.zeros(len(f))],np.c_[(c/l-1)/h,-c/(l*h),1/h]],axis=1),l*h/2
Q,ar=basis(x,f);lengths=N(x[f]-x[f[:,[1,2,0]]]);aspect=lengths.max(1)**2/(2*ar);w=ar*np.minimum(1,80/np.maximum(aspect,1));rows=np.repeat(np.arange(len(f)*2),3);cols=np.repeat(f[:,None,:],2,axis=1).ravel();Dg=coo_matrix((Q.ravel(),(rows,cols)),shape=(2*len(f),n)).tocsr();w0=np.repeat(w,2);K=Dg.T@diags(w0)@Dg
mass=np.maximum(np.bincount(f.ravel(),weights=np.repeat(ar/3,3),minlength=n),1e-6)
# Native exact source proximity between different sheet surfaces. Only
# the already approved model-specific ambiguous scapula owner points differ.
# Relative pair bands are geometric diagnostics and soft constraints.
pairs=[]
for i,k in enumerate([0,7,8,9]):
 a0=np.flatnonzero(labels==k)
 for l in [0,7,8,9][i+1:]:
  b0=np.flatnonzero(labels==l)
  for u,v in [(a0,b0),(b0,a0)]:
   d,j=cKDTree(X[v]).query(X[u]);ok=(d>1e-5)&(d<=2.0);pairs.append(np.c_[mp[u[ok]],mp[v[j[ok]]]])
pairs=np.unique(np.sort(np.concatenate(pairs),axis=1),axis=0);pairs=pairs[pairs[:,0]!=pairs[:,1]];i,j=pairs.T;dist=N(x[i]-x[j]);assert (dist>0).all();M=coo_matrix((np.r_[np.ones(len(i)),-np.ones(len(i))],(np.r_[np.arange(len(i)),np.arange(len(i))],np.r_[i,j])),shape=(len(i),n)).tocsr();pw=.6*np.clip((2.2-dist)/1.7,.1,1);lo=.5*dist;hi=2*dist
print('source sheets',n,'faces',len(f),'relative pairs',len(pairs),'seams',len(a),flush=True)
def jgrad(z):return (Dg@z).reshape(-1,2,3).transpose(0,2,1)
def project(z):
 u,s,v=np.linalg.svd(z,full_matrices=False);t=np.clip(s,.515,1.985);p=t[:,0]*t[:,1];c=np.sqrt(np.clip(p,.515,1.985)/p);t=np.clip(t*c[:,None],.515,1.985);p=t[:,0]*t[:,1];q=p<.515;t[q,0]=np.maximum(t[q,0],.515/t[q,1]);q=p>1.985;t[q,1]=np.minimum(t[q,1],1.985/t[q,0]);return (u*t[:,None,:])@v
def pairproj(z):
 l=N(z);return z*np.clip(l,lo,hi)[:,None]/np.maximum(l[:,None],1e-20)
def measures(v):
 t=v[f];edge=N(t-t[:,[1,2,0]])/lengths;area=N(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]))/(ar*2);s=np.linalg.svd(jgrad(v),compute_uv=False);pair=N(M@v);rows=[]
 for part in [0,7,8,9]:
  ff=f[labels[f0[:,0]]==part];t=v[ff];xx=x[ff];ctr=x[np.unique(ff)].mean(0);t-=ctr;xx-=ctr;vol=np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6;rv=np.einsum('ij,ij->i',xx[:,0],np.cross(xx[:,1],xx[:,2])).sum()/6;rows.append({'part':part,'volumeRatio':float(vol/rv)if abs(rv)>1e-12 else None})
 return {'edgeBad':int(((edge<.5)|(edge>2)).sum()),'areaBad':int(((area<.5)|(area>2)).sum()),'directionBad':int(((s[:,0]>2)|(s[:,1]<.5)).sum()),'minSingular':float(s[:,1].min()),'maxSingular':float(s[:,0].max()),'pairUpper':int((pair>hi+.0001).sum()),'pairLower':int((pair<lo-.0001).sum()),'pairMaxOver':float(np.max(pair-hi,initial=0)),'volume':rows}
stock=Path('/tmp/stock-native1100');rs=json.load(open(stock/'receipt.json'));assert rs['allPassed'];r=next(r for r in rs['source']if r['id']=='v59Lat');defn=r['files']
def get(root,m,dtype):
 b=(root/m['name']).read_bytes();assert H(b)==m['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
SR=get(stock/'reference',defn['rest'],'<f4').astype(float)/S;SF=get(stock/'reference',defn['faces'],'<u4');q=np.load('../../work0800/results/v59Lat-stock-map0800.npz');mf=q['face'];bar=q['bary'];assert len(mf)==len(X);assert (mf>=0).all()
# Rig input exact from original pose control. Replace coincident source
# seam target by average (same single unknown for both source indices).
rig=json.load(open(OUT/'rig-low-partial1100.json'));seamA=np.flatnonzero(labels==0)[sup['0']];seamB=np.flatnonzero(labels==9)[sup['9']];d,seamj=cKDTree(X[seamB]).query(X[seamA]);seamB=seamB[seamj]
def make_target(ang):
 r=next(r for r in rs['poses']if r['angle']==ang);sv=get(stock,r['files']['v59Lat'],'<f4').astype(float)/S;motion=np.einsum('ij,ijk->ik',bar,(sv-SR)[SF[mf]]);v=X+motion;v[seamA]=v[seamB]=(v[seamA]+v[seamB])/2;return v[I]
def exact_pins(ang,sel):
 r=rig[f'{ang:g}'];p=X[pins[sel]].copy()
 for ow,name in [(1,'scapula'),(2,'humerus')]:
  z=owners[sel]==ow;t=r[name];p[z]=Rotation.from_quat(t['q']).apply(p[z]-np.array(t['rest'])/S)+np.array(t['p'])/S
 return p
def save(v,angle,mode):
 raw=rd('sourceFloat32').copy();raw[active]=(v[mp[active]]*S).astype('<f4');assert np.array_equal(raw[seamA],raw[seamB]);p=OUT/f'low-{mode}-{angle:g}1100.f32';p.write_bytes(raw.tobytes());return H(raw.tobytes())
mode=sys.argv[1];steps=int(sys.argv[2]);angles=[float(t)for t in sys.argv[3:]]or [0,.25,.5,.75,1,1.25,1.5,1.75,2];sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);pi=mp[pins[sel]];assert len(np.unique(pi))==len(pi);pin=np.zeros(n,bool);pin[pi]=True;free=np.flatnonzero(~pin);fi=np.flatnonzero(pin)
lam=.025;data=mass*lam;A=K+diags(data)+M.T@diags(pw)@M;lu=splu(A[free][:,free].tocsc());Afix=A[free][:,pi]
print('factor complete',mode,'pins',len(pi),flush=True)
res={'scope':__doc__,'mode':mode,'sourceVertices':len(X),'sourceFaces':len(F),'activeUnknowns':n,'relativePairs':len(pairs),'rows':[],'releaseReady':False};prev=None;pt=None
for angle in angles:
 tar=make_target(angle);p=exact_pins(angle,sel)
 if prev is None:
  v=tar.copy();rhs=A@tar;v[pi]=p;v[free]=lu.solve(rhs[free]-Afix@p)
 else:
  v=prev+tar-pt;rhs=A@v;v[pi]=p;v[free]=lu.solve(rhs[free]-Afix@p)
 old=measures(v);dual=np.zeros((len(f),3,2));dp=np.zeros((len(pairs),3));start=time.monotonic()
 for it in range(steps):
  J=jgrad(v);Pj=project(J+dual);PJ=pairproj(M@v+dp)
  rhs=Dg.T@(w0[:,None]*(Pj-dual).transpose(0,2,1).reshape(-1,3))+M.T@(pw[:,None]*(PJ-dp))+data[:,None]*tar
  v[free]=lu.solve(rhs[free]-Afix@p);v[pi]=p;dual+=.8*(jgrad(v)-Pj);dp+=.8*(M@v-PJ)
  if it+1 in [8,32,64,128,steps]:
   z=(v*S).astype('<f4').astype(float)/S;mm=measures(z);print(mode,angle,it+1,mm['edgeBad'],mm['areaBad'],mm['directionBad'],mm['pairUpper'],mm['pairLower'],flush=True)
  # Strict numerical bands, independent full contact before using as qualified seed.
  if it>=7 and it%8==7 and mm['edgeBad']==mm['areaBad']==mm['directionBad']==mm['pairUpper']==mm['pairLower']==0:break
 z=(v*S).astype('<f4').astype(float)/S;mm=measures(z);sha=save(v,angle,mode);pinErr=N(z[pi]-p);exact=bool(np.array_equal((v[pi]*S).astype('<f4'),(p*S).astype('<f4')));assert exact
 row={'angle':angle,'iters':it+1,'before':old,'after':mm,'pinF32Exact':exact,'maxPinRoundingMm':float(pinErr.max()),'sha':sha,'seconds':time.monotonic()-start,'fromAngle':None if prev is None else res['rows'][-1]['angle'],'fullContactQualified':False};res['rows'].append(row);(OUT/f'low-continuation-{mode}1100.json').write_text(json.dumps(res,indent=2));print('DONE',row,flush=True)
 # Never propagate a diagnostic shape with failed material/pair bands.
 # Full contact must be checked before continuation beyond this neutral pilot.
 if mm['edgeBad']or mm['areaBad']or mm['directionBad']or mm['pairUpper']or mm['pairLower']:break
 prev=v.copy();pt=tar.copy()
 # Pilot returns control for independent contact audit before new angle.
 break
