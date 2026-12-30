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

"""Joint low-angle source material, proximity and curved humeral
contact correction. Starting failed transport is not accepted geometry.
Closed source component signed volumes only, not local volumetric proof."""
from scipy.ndimage import map_coordinates
mode=sys.argv[1];src=OUT/sys.argv[2];base=OUT/sys.argv[3];ang=0.;steps=int(sys.argv[4]);sel=owners!=1 if mode=='slide'else np.ones(len(pins),bool);pi=mp[pins[sel]];p0=exact_pins(ang,sel);raw0=np.fromfile(src,'<f4').reshape(-1,3);vtarget=raw0[I].astype(float)/S;vbase=np.fromfile(base,'<f4').reshape(-1,3)[I].astype(float)/S;assert np.array_equal(raw0[pins[sel]],(p0*S).astype('<f4'))
vtarget[pi]=vbase[pi]=p0;v=vtarget.copy();active0=N(vtarget-vbase)>1e-5;E=np.unique(np.sort(f[:,[[0,1],[1,2,0]]].reshape(-1,2),axis=1),axis=0) if False else np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0)
for _ in range(3):active0[E[active0[E].any(1)].ravel()]=True
active0[pairs[active0[pairs].any(1)].ravel()]=True;active0[pi]=False;free=np.flatnonzero(active0);fixed=np.flatnonzero(~active0);faceSel=active0[f].any(1);pairSel=active0[pairs].any(1);fd=np.repeat(faceSel,2);DL=Dg[fd];ML=M[pairSel];wf=w0[fd];pairW=2.0*pw[pairSel];l0=.515*dist[pairSel];h0=1.985*dist[pairSel]
# Reuse original humerus signed grid in exact rest coordinates, not the
# high-angle rig attached to its prior use. Original atlas/grid identity.
qg=np.load('../../work1030/results/sliding-grid-humerus-1.51030.npz');gm=json.load(open('../../work1030/results/grid-array-receipt1030.json'))['sliding-grid-humerus-1.51030.npz'];assert H(qg['grid'].tobytes())==gm['arrays']['grid']['sha'];grid=qg['grid'];origin=qg['origin'];step=float(qg['step']);grad=np.gradient(grid,step);r0=rig['0']['humerus'];rot=Rotation.from_quat(r0['q']);hp=np.array(r0['p'])/S;hr=np.array(r0['rest'])/S
def sdf(p):
 q=rot.inv().apply(p-hp)+hr;cr=((q-origin)/step).T;return map_coordinates(grid,cr,order=1,mode='constant',cval=8.),cr
# Baseline exact source point under rigid bone motion. At source-adjacent
# positive clearance, reserve .30mm (sampled oracle only).
cr0=((x-origin)/step).T;g0=map_coordinates(grid,cr0,order=1,mode='constant',cval=8.);bound=np.minimum(g0,.30);m0=active0&(g0<18)
# Grid bbox pad includes far source points only if moved toward bone.
d1,_=sdf(vtarget);m0|=active0&(d1<12)
def cp(v):
 u=v.copy();I0=np.flatnonzero(m0)
 for _ in range(3):
  d,c=sdf(u[I0]);gap=bound[I0]-d;ok=gap>1e-7
  if not ok.any():break
  c=c[:,ok];g=np.stack([map_coordinates(gx,c,order=1,mode='nearest')for gx in grad],axis=1);l=N(g);j=I0[ok];valid=l>.08;g=g[valid];j=j[valid]
  u[j]+=rot.apply(g/np.maximum(l[valid,None]**2,.3))*np.minimum(gap[ok][valid],2.)[:,None]
 u[fixed]=vtarget[fixed];return u
def residual(v):
 I0=np.flatnonzero(m0);d,_=sdf(v[I0]);g=bound[I0]-d;return int((g>.02).sum()),float(g.max(initial=0))
data=mass*.008;pc=mass*.15*m0;A=DL.T@diags(wf)@DL+ML.T@diags(pairW)@ML;Af=A[free][:,free]+diags((data+pc)[free]);lu=splu(Af.tocsc());rhsfix=A[free][:,fixed]@vtarget[fixed]
# Four closed source sheets: local shell volume equality is a numerical
# regularizer. Direct local volume and continuous qualification separate.
fparts=[f[labels[f0[:,0]]==k]for k in [0,7,8,9]];ctrs=[x[np.unique(g)].mean(0)for g in fparts]
def vols(v):
 z=[]
 for g,c in zip(fparts,ctrs):
  t=v[g]-c;z.append(float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6))
 return np.array(z)
vt=vols(x)
def vg(v):
 out=[]
 for g,c in zip(fparts,ctrs):
  t=v[g]-c;u=np.zeros_like(v)
  for j in range(3):np.add.at(u,g[:,j],np.cross(t[:,(j+1)%3],t[:,(j+2)%3])/6)
  out.append(u[free])
 return np.array(out)
print('active',len(free),'affectedFaces',faceSel.sum(),'pairs',pairSel.sum(),'contactNodes',m0.sum(),'source shell volumes',vt.tolist(),flush=True)
dual=np.zeros((faceSel.sum(),3,2));dp=np.zeros((pairSel.sum(),3));pos=cp(v);dualP=np.zeros_like(v);out=[];start=time.monotonic()
for it in range(steps):
 J=(DL@v).reshape(-1,2,3).transpose(0,2,1);Pj=project(J+dual);d=ML@v+dp;ln=N(d);PJ=d*np.clip(ln,l0,h0)[:,None]/np.maximum(ln[:,None],1e-20)
 rhs=DL.T@(wf[:,None]*(Pj-dual).transpose(0,2,1).reshape(-1,3))+ML.T@(pairW[:,None]*(PJ-dp))+data[:,None]*vtarget+pc[:,None]*(pos-dualP)
 z=v.copy();z[free]=lu.solve(rhs[free]-rhsfix);g=vg(v);u=np.stack([lu.solve(j)for j in g]);den=np.einsum('aij,bij->ab',g,u);wanted=vt-vols(v)-np.einsum('ij,aij->a',z[free]-v[free],g);z[free]+=np.einsum('a,aij->ij',np.linalg.solve(den,wanted),u)
 v=.15*v+.85*z;v[fixed]=vtarget[fixed];v[pi]=p0
 dual+=.8*((DL@v).reshape(-1,2,3).transpose(0,2,1)-Pj);dp+=.8*(ML@v-PJ);pos=cp(v+dualP);dualP+=.75*(v-pos);dualP[~m0]=0
 if it+1 in [8,32,64,128,192,256,steps]:
  vv=cp(v);z=(vv*S).astype('<f4').astype(float)/S;mm=measures(z);raw=raw0.copy();raw[active]=(vv[mp[active]]*S).astype('<f4');assert np.array_equal(raw[seamA],raw[seamB])and np.array_equal(raw[pins[sel]],(p0*S).astype('<f4'));p=OUT/f'low-humerus-joint-{mode}-{it+1}1100.f32';p.write_bytes(raw.tobytes());row={'iter':it+1,'shape':mm,'gridResidual':residual(z),'shellRatio':(vols(z)/vt).tolist(),'maxMoveMm':float(N(vv-vtarget).max()),'sha':H(raw.tobytes()),'seconds':time.monotonic()-start};out.append(row);print(row,flush=True)
(OUT/f'low-humerus-joint-{mode}1100.json').write_text(json.dumps({'scope':'Joint source metric and curved humeral contact projection with closed shell volume regularizer, not qualified.','transportSHA':H(src.read_bytes()),'rows':out,'releaseReady':False},indent=2))
