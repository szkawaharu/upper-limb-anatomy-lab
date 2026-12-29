"""Correct only sampled shape worsening of smooth 87–90 ramp while retaining
exact 87/90 endpoints, fixed attachments, and old absolute tests. A relative
screen cannot qualify pre-existing violations, continuous contact or release."""
import numpy as np,json,hashlib
from pathlib import Path as P
from scipy.optimize import least_squares
from scipy.sparse import csr_matrix
S=.00555
H=lambda b:hashlib.sha256(b).hexdigest()
D=P('replay/recovery1226-1830/work/next90/1830-p90-trap-80-90-smallface.npz');assert hashlib.file_digest(open(D,'rb'),'sha256').hexdigest()=='5b598ebba68affab46d97c9d1a20c18c8700a26d4179715024155a1d22cee8d0'
z=np.load(D);A=z['anglesDeg'];X=z['rest'];F=z['sourceFaces'];C=z['classes'];Q=z['nodesWorldFloat32'];N=lambda x:np.linalg.norm(x,axis=-1)
p=P('repo/research/20261230-0400/divfree100-cumulative-0.35-0400.npz');assert H(p.read_bytes())=='de893ac4f877919bd2fe54bf514328cde12961c3ec6a8662d34d65ddad22ee59';d=np.load(p);idx=d['index'];target=d['position'];assert not C[idx].any();diff=target.astype(float)-Q[-1,idx].astype(float)
E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);L=N(X[E[:,1]]-X[E[:,0]]);A0=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));ctr=X.mean(0);x=X[F]-ctr;V0=np.einsum('ij,ij->i',x[:,0],np.cross(x[:,1],x[:,2])).sum()/6
def metric(q):
 v=q.astype(float)/S;e=N(v[E[:,1]]-v[E[:,0]])/L;a=N(np.cross(v[F[:,1]]-v[F[:,0]],v[F[:,2]]-v[F[:,0]]))/A0;vv=v[F]-ctr;vol=float(np.einsum('ij,ij->i',vv[:,0],np.cross(vv[:,1],vv[:,2])).sum()/(6*V0));return e,a,vol
severity=lambda x:np.maximum(.5-x,0)+np.maximum(x-2,0)
bad=lambda x:(x<.5)|(x>2)
def ramp(i):
 t=(A[i]-87)/3;w=t*t*(3-2*t);q=Q[i].copy();q[idx]=(q[idx].astype(float)+w*diff).astype('<f4');return q
ks=np.flatnonzero(A>=87);seed=set();rows0=[]
for i in ks:
 be,ba,bv=metric(Q[i]);ce,ca,cv=metric(ramp(i));ee=np.flatnonzero(severity(ce)>severity(be)+1e-10);ff=np.flatnonzero(severity(ca)>severity(ba)+1e-10);seed.update(E[ee].ravel());seed.update(F[ff].ravel());rows0.append((be,ba,bv))
for _ in range(2):seed.update(E[np.isin(E,list(seed)).any(1)].ravel())
ix=np.array(sorted(x for x in seed if C[x]==0),int);assert len(ix)>0;mv=np.full(len(X),-1,int);mv[ix]=np.arange(len(ix));ei=np.flatnonzero(np.isin(E,ix).any(1));fi=np.flatnonzero(np.isin(F,ix).any(1));ee=E[ei];ff=F[fi];LL=L[ei];AA=A0[fi];nd=3*len(ix)
print('support',len(ix),'edges',len(ee),'faces',len(ff),flush=True)
prev=np.zeros(nd);output=[];rows=[];union=np.unique(np.r_[idx,ix]);O=P('checkpoint0500')
for j,i in enumerate(ks):
 be,ba,bv=rows0[j];base=ramp(i);v0=base.astype(float)/S
 # Preserve original absolute limits whenever original passes; existing bad
 # values are never accepted as absolute pass. Strictly prohibit extra severity.
 le=np.minimum(.5,be[ei]);he=np.maximum(2.,be[ei]);la=np.minimum(.5,ba[fi]);ha=np.maximum(2.,ba[fi])
 def fn(d):
  v=v0.copy();v[ix]+=d.reshape(-1,3);u=v[ee[:,1]]-v[ee[:,0]];elen=N(u);er=elen/LL;a,b,c=v[ff].transpose(1,0,2);p1=b-a;p2=c-a;cr=np.cross(p1,p2);area=N(cr);ar=area/AA;return v,u,elen,er,p1,p2,cr,area,ar
 # Reserve extra tiny margin only on currently violating ratios, avoiding
 # modifying any already good narrow original support.
 er0=fn(np.zeros(nd))[3];ar0=fn(np.zeros(nd))[8]
 em=5e-6;am=5e-6
 le=np.where(er0<le,le+em,le);he=np.where(er0>he,he-em,he);la=np.where(ar0<la,la+am,la);ha=np.where(ar0>ha,ha-am,ha)
 def residual(d):
  _,_,_,er,_,_,_,_,ar=fn(d)
  return np.r_[np.minimum(er-le,0)+np.maximum(er-he,0),np.minimum(ar-la,0)+np.maximum(ar-ha,0),d*.0001,(d-prev)*.00008]
 def jac(d):
  _,u,elen,er,p1,p2,cr,area,ar=fn(d);ge=u/np.maximum(elen[:,None],1e-30)/LL[:,None];ge*=((er<le)|(er>he))[:,None]
  n=cr/np.maximum(area[:,None],1e-30);gb=np.cross(p2,n)/AA[:,None];gc=np.cross(n,p1)/AA[:,None];ga=-gb-gc;ws=((ar<la)|(ar>ha))[:,None];rs=[];cs=[];vs=[]
  def app(ids,g,off):
   ok=mv[ids]>=0
   for k in range(3):rs.extend((off+np.flatnonzero(ok)).tolist());cs.extend((mv[ids[ok]]*3+k).tolist());vs.extend(g[ok,k].tolist())
  app(ee[:,0],-ge,0);app(ee[:,1],ge,0)
  for k,g in enumerate([ga*ws,gb*ws,gc*ws]):app(ff[:,k],g,len(ee))
  off=len(ee)+len(ff);rs.extend(range(off,off+2*nd));cs.extend(list(range(nd))*2);vs.extend([.0001]*nd+[.00008]*nd);return csr_matrix((vs,(rs,cs)),shape=(off+2*nd,nd))
 if j==0 or j==len(ks)-1:delta0=np.zeros(nd)
 else:
  opt=least_squares(residual,np.clip(prev,-.15,.15),jac=jac,bounds=(-.15,.15),max_nfev=80,ftol=1e-9,gtol=1e-9,xtol=1e-9);delta0=opt.x
 q=base.copy();q[ix]=((v0[ix]+delta0.reshape(-1,3))*S).astype('<f4');assert np.array_equal(q[C!=0],Q[i,C!=0]);ce,ca,cv=metric(q)
 we=np.flatnonzero(severity(ce)>severity(be)+1e-9);wa=np.flatnonzero(severity(ca)>severity(ba)+1e-9);ne=np.flatnonzero(bad(ce)&~bad(be));na=np.flatnonzero(bad(ca)&~bad(ba));cur=(q[ix].astype(float)-base[ix].astype(float)).ravel()/S;maxjump=float(N((cur-prev).reshape(-1,3)).max());prev=cur
 row={'angle':float(A[i]),'newEdge':ne.tolist(),'newFace':na.tolist(),'worseEdge':we.tolist(),'worseFace':wa.tolist(),'absoluteEdgeBad':int(bad(ce).sum()),'absoluteFaceBad':int(bad(ca).sum()),'volume':cv,'maxLocalRepairMm':float(N(cur.reshape(-1,3)).max()),'maxLocalStepMm':maxjump};rows.append(row);output.append(q[union]);
 if j%8==0 or len(we)+len(wa):print(row,flush=True)
assert np.array_equal(output[0],Q[ks[0],union]);last=Q[-1].copy();last[idx]=target;assert np.array_equal(output[-1],last[union])
res={'scope':__doc__,'sourceSHA':hashlib.file_digest(open(D,'rb'),'sha256').hexdigest(),'frames':len(rows),'localSupport':len(ix),'allRelative':not any(r['newEdge']or r['newFace']or r['worseEdge']or r['worseFace']or not .95<=r['volume']<=1.05 for r in rows),'allAbsolute':not any(r['absoluteEdgeBad']or r['absoluteFaceBad']for r in rows),'worstLocalStepMm':max(r['maxLocalStepMm']for r in rows),'releaseReady':False,'rows':rows};(O/'ramp-local-repair0500.json').write_text(json.dumps(res,indent=2));print({k:v for k,v in res.items()if k!='rows'},flush=True)
if res['allRelative']:np.savez_compressed(O/'ramp87-90-relative-shape-only0500.npz',index=union,angles=A[ks],position=np.stack(output),sourceSHA=res['sourceSHA'])
