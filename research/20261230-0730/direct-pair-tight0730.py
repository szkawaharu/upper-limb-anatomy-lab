"""Research static 87-degree native lat/serratus contact. Optimize actual
source-separated triangle pair halfspaces, with near-pair guards, exact
edge/area and signed volume costs, fixed source owner/seam constraints.
No production acceptance. Exact independent pair/bone/self audit required."""
import numpy as np,json,hashlib,sys,re,time
from pathlib import Path
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import dijkstra
from scipy.spatial.transform import Rotation
from scipy.optimize import minimize
import vtk
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
R=Path('research');D=Path('../../work0730/results');OLD=Path('../results')
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();EPS=.25
s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('# Independent tiny brute-force')],'source SAT helper','exec'))
P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').astype(int).reshape(-1,3);L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3).astype(float)/S;labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels'];idx=read('sourceIndex');pins=idx[read('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));fixed=set(pins.tolist())
for k,ids in sup['coincidentSourceCoordinates'].items():fixed.update(np.flatnonzero(labels==int(k))[np.array(ids,int)].tolist())
fixed.update(np.flatnonzero(~np.isin(labels,[0,7,8,9])).tolist());q=np.load(OLD/'serratus-native-repaired-870700.npz');Y=q['restF32'].astype(float)/S;Q=q['positionsF32'].astype(float)/S;G=q['faces'].astype(int);C=q['classes'];nlat=len(X);xx=np.r_[X,Y];yy=np.r_[L,Q];ff=np.r_[F,G+nlat];fixed=np.asarray(sorted(set(fixed)|set((np.flatnonzero(C!=0)+nlat).tolist())),int)
assert H((L*S).astype('<f4').tobytes()).startswith('1d5b1a01')
orig=(yy*S).astype('<f4');nall=len(xx)
edge=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Le=N(xx[edge[:,1]]-xx[edge[:,0]]);Ae=N(np.cross(xx[ff[:,1]]-xx[ff[:,0]],xx[ff[:,2]]-xx[ff[:,0]]))
def axes(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);v=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],1);ln=N(v);v=v/np.maximum(ln[:,:,None],1e-30);return np.concatenate([v,-v],1),np.concatenate([ln,ln],1)
def gap(A,B,n):
 o=A[:,0:1];return np.einsum('nvi,nki->nkv',A-o,n).min(2)-np.einsum('nvi,nki->nkv',B-o,n).max(2)
def frame(t):
 e=t[:,1]-t[:,0];e=e/np.maximum(N(e)[:,None],1e-30);n=np.cross(e,t[:,2]-t[:,0]);n=n/np.maximum(N(n)[:,None],1e-30);return np.stack([e,np.cross(n,e),n],2)
def transport(n,base,pose):return np.einsum('nij,nkj,nk->ni',frame(pose),frame(base),n)
# Direction prior from earlier independent closed-surface source-outside/current-inside tests;
# no use of rejected shapes as geometry.
ex=np.load(OLD/'native-pair-exits0700.npz');sheet_prior={};tree={}
for k in (0,7,8,9):
 ids=np.r_[ex[f'lat{k}-ids'],ex[f'serr{k}-ids']+nlat];dr=np.r_[ex[f'lat{k}-dirs'],-ex[f'serr{k}-dirs']];tree[k]=(cKDTree(yy[ids]),dr)
def preferred(a,lo):
 p=np.zeros((len(a),3))
 for k,(t,d) in tree.items():
  mask=lo==k
  if not mask.any():continue
  ds,ii=t.query(a[mask],k=min(12,len(d)));w=1/(ds+.75)**2;v=np.einsum('nk,nki->ni',w,d[ii]);p[mask]=v/np.maximum(N(v)[:,None],1e-30)
 return p
def contact_rows(v,mode):
 aa=v[F];bb=v[G+nlat];rows=[];stats=[]
 for ii,jj in broad(aa,bb):
  for z in range(0,len(ii),2000):
   i=ii[z:z+2000];j=jj[z:z+2000];a=aa[i];b=bb[j];n,ln=axes(a,b);g=gap(a,b,n);g[ln<1e-12]=-np.inf;mx=g.max(1);sel=mx<=EPS
   if not sel.any():continue
   i=i[sel];j=j[sel];a=a[sel];b=b[sel];n=n[sel];g=g[sel];mx=mx[sel];ar=X[F[i]];br=Y[G[j]];nr,lr=axes(ar,br);gr=gap(ar,br,nr);gr[lr<1e-12]=-np.inf;ri=gr.argmax(1);rg=gr[np.arange(len(i)),ri];sel=rg>1e-7
   if not sel.any():continue
   i=i[sel];j=j[sel];a=a[sel];b=b[sel];n=n[sel];g=g[sel];mx=mx[sel];ar=ar[sel];br=br[sel];ref=nr[np.arange(len(ri)),ri][sel];ra=transport(ref,ar,a);rb=transport(ref,br,b);rr=ra+rb;rr/=np.maximum(N(rr)[:,None],1e-30)
   prior=preferred((a.mean(1)+b.mean(1))*.5,labels[F[i,0]]);pref=rr+prior*mode;pref/=np.maximum(N(pref)[:,None],1e-30)
   # For separated near pairs keep the actual existing axis. For intersecting
   # pairs score source-transport AND a coherent layer direction against gap.
   n=np.concatenate([n,ra[:,None],rb[:,None],rr[:,None],pref[:,None]],1);g=np.concatenate([g,gap(a,b,n[:,-4:])],1)
   al=np.einsum('nki,ni->nk',n,pref);score=g+.25*al;score[al<.12]=-np.inf
   jj0=score.argmax(1);fallback=~np.isfinite(score[np.arange(len(i)),jj0]);jj0[fallback]=g[fallback].argmax(1);separated=mx>.001;jj0[separated]=g[separated].argmax(1)
   ax=n[np.arange(len(i)),jj0];gg=g[np.arange(len(i)),jj0];rows.append((i,j,ax,gg,mx));stats.append(np.c_[gg,mx])
 if not rows:raise RuntimeError('no near contacts')
 i,j,ax,gg,mx=[np.concatenate([r[k]for r in rows])for k in range(5)]
 print('near',len(i),'SAT new',int((mx<=1e-7).sum()),'gap',np.quantile(gg,[0,.1,.5,.9,1]),flush=True)
 return i,j,ax,gg,mx
# Include seed region around original and repeated-exit contact points.
i,j,ax,gg,mx=contact_rows(yy,1.0);seed=np.unique(np.r_[F[i].ravel(),(G[j]+nlat).ravel()]);a,b=edge.T
graph=coo_matrix((np.r_[Le,Le],(np.r_[a,b],np.r_[b,a])),shape=(nall,nall)).tocsr();dist=dijkstra(graph,indices=seed,min_only=True,directed=False);active=np.flatnonzero((dist<=8)&~np.isin(np.arange(nall),fixed));mv=np.full(nall,-1,int);mv[active]=np.arange(len(active));nd=3*len(active);print('active',len(active),'fixed',len(fixed),flush=True)
def mat(ids,grad):
 rr=[];cc=[];vv=[];nr=len(ids)
 for j in range(ids.shape[1]):
  v=mv[ids[:,j]];ok=np.flatnonzero(v>=0);rr.extend(np.repeat(ok,3));cc.extend((v[ok,None]*3+np.arange(3)).ravel());vv.extend(grad[ok,j].ravel())
 return coo_matrix((vv,(rr,cc)),shape=(nr,nd)).tocsr()
ee=edge[np.isin(edge,active).any(1)];Le0=N(xx[ee[:,1]]-xx[ee[:,0]]);f0=ff[np.isin(ff,active).any(1)];Ae0=N(np.cross(xx[f0[:,1]]-xx[f0[:,0]],xx[f0[:,2]]-xx[f0[:,0]]));print('affected',len(ee),len(f0))
# Edge-smoothness for displacement, not mesh shrinkage.
av=mv[ee[:,0]];bv=mv[ee[:,1]];rr=[];cc=[];vals=[]
for v,sgn in [(av,-1),(bv,1)]:
 ok=np.flatnonzero(v>=0);rr.extend((3*ok[:,None]+np.arange(3)).ravel());cc.extend((3*v[ok,None]+np.arange(3)).ravel());vals.extend(np.repeat(sgn/np.sqrt(np.maximum(Le0[ok],.25)),3))
Lmat=coo_matrix((vals,(rr,cc)),shape=(3*len(ee),nd)).tocsr()
# Near-bone normal displacement guard, same exact source, not new attachment.
AT=Path('/tmp/atlas0530');s=S;atlas=json.load(open(R/'20261230-0330/atlas-receipt0330.json'));ids0={r['id']:r for r in atlas['verified']};bcode=(R/'fixed_contact0530.py').read_text();exec(compile(bcode[bcode.index('class Bone:'):bcode.index('rows=[]')],'bone helper','exec'))
bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};html=Path('index.html').read_text();man=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones.update({r['id']:r['file']for r in man});assert len(bones)==82
rig=json.load(open(OLD/'rig-stock86-87.json'))['87'];identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]};bi=[];bg=[]
for name,file in bones.items():
 raw=(AT/file).read_bytes();rec=ids0[file[:-4]];assert H(raw)==rec['sha256'];num=int(np.frombuffer(raw,'<u4',count=1,offset=80)[0]);dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('flag','<u2')]);v=np.frombuffer(raw,dt,count=num,offset=84)['v'].reshape(-1,3).astype(float);v=np.c_[-(v[:,0]+14),1.70/S+v[:,2]-1341,v[:,1]+72+.08/S];lo=v.min(0);hi=v.max(0);r=rig.get(name,identity);rot=Rotation.from_quat(r['q']);pos=np.array(r['p'])/S;rest=np.array(r['rest'])/S;Qb=rot.inv().apply(yy[active]-pos)+rest;sel=np.flatnonzero(((Qb>=lo-1.5)&(Qb<=hi+1.5)).all(1))
 if not len(sel):continue
 b=Bone(file,identity);ds=b.signed(Qb[sel],False,2.5);ok=(ds<2.5)&(ds>-3.);sel=sel[ok]
 if not len(sel):continue
 bg.extend(rot.apply(b.grad(Qb[sel])));bi.extend(active[sel])
BM=mat(np.array(bi)[:,None],np.array(bg)[:,None,:]);print('boneGuard',len(bi),flush=True)
# Component signed-volume exact changed-face formula.
comps=[]
for k,f in [(str(k),F[(labels[F]==k).all(1)])for k in (0,7,8,9)]+[('serratus',G+nlat)]:
 ctr=xx[np.unique(f)].mean(0)
 def vol(z):return np.einsum('ij,ij->i',z[:,0],np.cross(z[:,1],z[:,2])).sum()/6
 ref=vol(xx[f]-ctr);vb=vol(yy[f]-ctr);sel=np.isin(f,active).any(1);t=f[sel];part=vol(yy[t]-ctr);comps.append((k,t,ctr,ref,vb,part))
def metrics(v):
 er=N(v[edge[:,1]]-v[edge[:,0]])/Le;ar=N(np.cross(v[ff[:,1]]-v[ff[:,0]],v[ff[:,2]]-v[ff[:,0]]))/Ae;vo={}
 for k,f,c,r,b,p in comps:vo[k]=float((b-p+vol(v[f]-c))/r)
 return {'edgeBad':int(((er<.5)|(er>2)).sum()),'faceBad':int(((ar<.5)|(ar>2)).sum()),'volumes':vo,'maxMoveMm':float(N(v-yy).max())}
# Extract current contact rows in linear displacement coordinates; all 9
# vertex-pair inequalities enforce one true separating plane for each pair.
def pair_matrix(v,mode):
 i,j,n,gg,mx=contact_rows(v,mode);aa=np.repeat(F[i],3,1).ravel();bb=np.tile(G[j]+nlat,(1,3)).ravel();nn=np.repeat(n,9,0);I=np.c_[aa,bb];M=mat(I,np.stack([nn,-nn],1));base=np.einsum('ni,ni->n',yy[aa]-yy[bb],nn)
 # Weight dense pair contributions by local multiplicity. Already-separated
 # pairs are guards only and retain a small positive gap.
 w=np.repeat(np.where(mx<=.001,1.,.65),9)
 rhs=np.repeat(np.minimum(np.maximum(mx,.0),.025),9)-base
 rhs[mx.repeat(9)<=.001]=.015-base[mx.repeat(9)<=.001]
 keep=np.diff(M.indptr)>0;return M[keep],rhs[keep],w[keep],int((mx<=1e-7).sum())
# Sparse gradients for length/area barriers.
def accum(g,ids,values):
 ix=mv[ids];ok=ix>=0
 for ax in range(3):g[:,ax]+=np.bincount(ix[ok],weights=values[ok,ax],minlength=len(active))
def optimize(v0,mode,contactweight,iterations,stage):
 M,rhs,w,count=pair_matrix(v0,mode);print('contactRows',M.shape,flush=True)
 start=(v0[active]-yy[active]).ravel();xstart=start.copy();calls=0
 smooth=3.;shapeW=350.;volumeW=25000000.;boneW=30.
 lo=np.maximum(-6.,start-.9);hi=np.minimum(6.,start+.9)
 def fun(d):
  nonlocal calls
  calls+=1;z=yy.copy();z[active]+=d.reshape(-1,3);g=np.zeros((len(active),3));l=0.
  e=np.minimum(M@d-rhs,0.)*w;ll=contactweight*np.dot(e,e);l+=ll;g+=(2*contactweight*(M.T@(e*w))).reshape(-1,3)
  h=Lmat@d;l+=smooth*np.dot(h,h);g+=(2*smooth*(Lmat.T@h)).reshape(-1,3)
  h=BM@d;l+=boneW*np.dot(h,h);g+=(2*boneW*(BM.T@h)).reshape(-1,3)
  l+=.015*np.dot(d,d);g+=.03*d.reshape(-1,3)
  u=z[ee[:,1]]-z[ee[:,0]];ln=N(u);er=ln/Le0;exr=np.minimum(er-.503,0)+np.maximum(er-1.997,0);ls=shapeW*np.dot(exr,exr);l+=ls;gg=2*shapeW*exr[:,None]*u/(np.maximum(ln[:,None],1e-30)*Le0[:,None]);accum(g,ee[:,0],-gg);accum(g,ee[:,1],gg)
  A,B,C=z[f0].transpose(1,0,2);ab=B-A;ac=C-A;cr=np.cross(ab,ac);n=N(cr);ar=n/Ae0;ea=np.minimum(ar-.503,0)+np.maximum(ar-1.997,0);l+=shapeW*np.dot(ea,ea);nr=cr/np.maximum(n[:,None],1e-30);gb=np.cross(ac,nr)/Ae0[:,None];gc=np.cross(nr,ab)/Ae0[:,None];ga=-gb-gc
  for j,gr in enumerate((ga,gb,gc)):accum(g,f0[:,j],2*shapeW*ea[:,None]*gr)
  for k,f,c,r,b,p in comps:
   a=z[f]-c;dv=(vol(a)-p)/r;l+=volumeW*dv*dv
   for j in range(3):accum(g,f[:,j],(2*volumeW*dv/(6*r))*np.cross(a[:,(j+1)%3],a[:,(j+2)%3]))
  if calls%30==0:print('call',calls,'loss',round(l,2),'pair',round(ll,2),'edge',round(ls,2),'time',round(time.monotonic()-t0,1),flush=True)
  return float(l),g.ravel()
 t0=time.monotonic();opt=minimize(fun,start,method='L-BFGS-B',jac=True,bounds=list(zip(lo,hi)),options={'maxiter':iterations,'ftol':1e-7,'gtol':1e-5,'maxcor':8,'maxls':20})
 z=yy.copy();z[active]+=opt.x.reshape(-1,3);raw=(z*S).astype('<f4');assert np.array_equal(raw[fixed],orig[fixed]);z=raw.astype(float)/S
 out=metrics(z);out.update({'stage':stage,'mode':mode,'contactWeight':contactweight,'iterations':int(opt.nit),'objective':float(opt.fun),'pairLoss':float(np.maximum(rhs-M@opt.x,0).mean()),'pairRows':len(rhs),'baseSAT':count,'elapsed':time.monotonic()-t0});I=np.flatnonzero((raw!=orig).any(1));p=D/f'direct-{stage}0730.npz';np.savez_compressed(p,index=I.astype('<u4'),position=raw[I],latCount=nlat);out.update({'file':p.name,'sha':H(p.read_bytes())});print(out,flush=True);return z,out
# Tests start independently from exact unqualified transported-native baseline.
res={'scope':__doc__,'baseline':metrics(yy),'rows':[],'releaseReady':False};print(res['baseline'],flush=True)
mode=float(sys.argv[1]) if len(sys.argv)>1 else 1.
z=yy
for stage in range(1,4):
 z,out=optimize(z,mode,5. if stage==1 else 8.,180,str(mode)+'-'+str(stage));res['rows'].append(out);(D/f'direct-pair-constrained-{mode}0730.json').write_text(json.dumps(res,indent=2))
