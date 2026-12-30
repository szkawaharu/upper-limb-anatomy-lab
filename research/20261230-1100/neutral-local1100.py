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

# Repair neutral pilot in only the failed source metric/relative regions,
# keeping all other vertices, true pins, and coincident seams unchanged.
mode=sys.argv[1];src=OUT/sys.argv[2];ang=float(sys.argv[3]);steps=int(sys.argv[4]);sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);pi=mp[pins[sel]];p0=exact_pins(ang,sel);vbase=np.fromfile(src,'<f4').reshape(-1,3)[I].astype(float)/S;assert np.array_equal((vbase[pi]*S).astype('<f4'),(p0*S).astype('<f4'))
vbase[pi]=p0;v=vbase.copy();prev=measures((v*S).astype('<f4').astype(float)/S);print('input',prev,flush=True)
# Identify exact source face violations and pair violations.
def fail(z):
 t=z[f];ed=N(t-t[:,[1,2,0]])/lengths;area=N(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]))/(ar*2);sv=np.linalg.svd(jgrad(z),compute_uv=False);bf=((ed<.5)|(ed>2)).any(1)|(area<.5)|(area>2)|(sv[:,0]>2)|(sv[:,1]<.5);pd=N(M@z);bp=(pd>hi+.0001)|(pd<lo-.0001);return bf,bp
bf,bp=fail((v*S).astype('<f4').astype(float)/S);E=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
active0=np.zeros(n,bool);active0[f[bf].ravel()]=True;active0[pairs[bp].ravel()]=True
for _ in range(4):active0[E[active0[E].any(1)].ravel()]=True
# Include directly adjacent source sheet pairs so material motion does
# not amplify separation outside the selected component.
active0[pairs[active0[pairs].any(1)].ravel()]=True
active0[pi]=False;free=np.flatnonzero(active0);fixed=np.flatnonzero(~active0)
faceSel=active0[f].any(1);pairSel=active0[pairs].any(1);fd=np.repeat(faceSel,2)
DL=Dg[fd];ML=M[pairSel];wf=w0[fd];pairW=pw[pairSel]*7.;l0=.515*dist[pairSel];h0=1.985*dist[pairSel];wm=mass[free]*.0005
A=DL.T@diags(wf)@DL+ML.T@diags(pairW)@ML;A0=A[free][:,free]+diags(wm);lu=splu(A0.tocsc());rhsfix=A[free][:,fixed]@vbase[fixed]
def pproject(z):
 u,s,v=np.linalg.svd(z,full_matrices=False);t=np.clip(s,.525,1.975);p=t[:,0]*t[:,1];c=np.sqrt(np.clip(p,.525,1.975)/p);t=np.clip(t*c[:,None],.525,1.975);p=t[:,0]*t[:,1];q=p<.525;t[q,0]=np.maximum(t[q,0],.525/t[q,1]);q=p>1.975;t[q,1]=np.minimum(t[q,1],1.975/t[q,0]);return(u*t[:,None,:])@v
def qproject(z):
 l=N(z);return z*np.clip(l,l0,h0)[:,None]/np.maximum(l[:,None],1e-20)
print('active',len(free),'affected faces',faceSel.sum(),'pairs',pairSel.sum(),'source failures',bf.sum(),bp.sum(),flush=True)
dual=np.zeros((faceSel.sum(),3,2));dp=np.zeros((pairSel.sum(),3));out=[]
for it in range(steps):
 J=(DL@v).reshape(-1,2,3).transpose(0,2,1);Pj=pproject(J+dual);PJ=qproject(ML@v+dp);rhs=DL.T@(wf[:,None]*(Pj-dual).transpose(0,2,1).reshape(-1,3))+ML.T@(pairW[:,None]*(PJ-dp))
 v[free]=lu.solve(rhs[free]-rhsfix+wm[:,None]*vbase[free]);v[pi]=p0
 dual+=.85*((DL@v).reshape(-1,2,3).transpose(0,2,1)-Pj);dp+=.85*(ML@v-PJ)
 if it+1 in [8,32,64,128,256,512,steps]:
  mm=measures((v*S).astype('<f4').astype(float)/S);sha=save(v,ang,f'{mode}-local-{it+1}');row={'iter':it+1,'shape':mm,'candidateSHA':sha,'maxCorrectionMm':float(N(v-vbase).max())};out.append(row);print(row,flush=True)
  if not any(mm[k]for k in ['edgeBad','areaBad','directionBad','pairUpper','pairLower']):break
(OUT/f'low-local-{mode}1100.json').write_text(json.dumps({'scope':'Local recovery from neutral diagnostic only, same exact owner/seam pins; no contact or release acceptance.','inputSHA':H(src.read_bytes()),'rows':out,'releaseReady':False},indent=2))
