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

# Positive cotangent graph gives a partition of unity without overshoot.
# Cross-sheet proximity contributes to smooth weights, not a new owner.
from scipy.sparse import csr_matrix
T=K.tocoo();ok=(T.row!=T.col)&(T.data<0);A0=coo_matrix((-T.data[ok],(T.row[ok],T.col[ok])),shape=K.shape).tocsr();A0=(A0+A0.T)*.5;L=diags(np.asarray(A0.sum(1)).ravel())-A0+M.T@diags(.12*pw)@M
# Native stock weight is a weak prior, not a hard attachment.
wstock=q['stockWeight'].astype(float);wstock[seamA]=wstock[seamB]=(wstock[seamA]+wstock[seamB])/2;wstock=np.clip(wstock[I],0,1)
prior=np.c_[1-wstock,np.zeros(n),wstock]
def mulq(a,b):
 return np.concatenate([a[...,3:]*b[...,:3]+b[...,3:]*a[...,:3]+np.cross(a[...,:3],b[...,:3]),(a[...,3:]*b[...,3:]-np.sum(a[...,:3]*b[...,:3],axis=-1,keepdims=True))],axis=-1)
def conj(a):return a*np.array([-1,-1,-1,1])
def skin(w,angle):
 r=rig[f'{angle:g}'];Q0=[np.array([0.,0.,0.,1.])];D0=[np.zeros(4)]
 for name in ['scapula','humerus']:
  a=r[name];q0=np.array(a['q']);rot=Rotation.from_quat(q0);t=np.asarray(a['p'])/S-rot.apply(np.asarray(a['rest'])/S)
  Q0.append(q0);D0.append(.5*mulq(np.r_[t,0.],q0))
 qr=w@np.array(Q0);qd=w@np.array(D0);l=N(qr);qr/=l[:,None];qd/=l[:,None];qd-=qr*np.sum(qr*qd,axis=1)[:,None];trans=2*mulq(qd,conj(qr))[:,:3]
 v=Rotation.from_quat(qr).apply(x)+trans
 return v
mode=sys.argv[1];sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);pi=mp[pins[sel]];pin=np.zeros(n,bool);pin[pi]=True;free=np.flatnonzero(~pin);wp=np.eye(3)[owners[sel]];out=[]
for lam in [.0005,.004,.02]:
 weight=mass*lam;A=L+diags(weight);lu=splu(A[free][:,free].tocsc());w=prior.copy();w[pi]=wp;w[free]=lu.solve((weight[:,None]*prior)[free]-A[free][:,pi]@wp);print(mode,lam,'weight min/max',w.min(),w.max(), 'sum dev',abs(w.sum(1)-1).max(),flush=True)
 assert w.min()>-1e-8 and w.max()<1+1e-8
 w=np.clip(w,0,1);w/=w.sum(1)[:,None];w[pi]=wp
 for ang in [0,1,2,5,10]:
  v=skin(w,ang);p0=exact_pins(ang,sel);assert N(v[pi]-p0).max()<1e-9;v[pi]=p0;z=(v*S).astype('<f4').astype(float)/S;m0=measures(z);raw=rd('sourceFloat32').copy();raw[active]=(v[mp[active]]*S).astype('<f4');assert np.array_equal(raw[seamA],raw[seamB]);p=OUT/f'low-harmonic-{mode}-{lam:g}-{ang:g}1100.f32';p.write_bytes(raw.tobytes());row={'mode':mode,'lambda':lam,'angle':ang,'shape':m0,'sha':H(raw.tobytes()),'pinsExact':True};out.append(row);print(row,flush=True)
 # Save exact weight field once (parameterized all angles).
 p=OUT/f'low-harmonic-{mode}-{lam:g}1100.npz';np.savez_compressed(p,index=I.astype('<u4'),weights=w.astype('<f8'));print('weightSHA',H(p.read_bytes()),flush=True)
 (OUT/f'low-harmonic-{mode}1100.json').write_text(json.dumps({'scope':'Source-weight diagnostic, independent contact and continuous proof required. No clinical or release acceptance; unaccepted poses not warm starts.','rows':out,'releaseReady':False},indent=2))
