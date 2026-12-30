"""Repair newly violating face directions, edge/area ratios and local shared
contact rows jointly in a small source-graph neighborhood; old invalid
faces are reported separately, never accepted. Fixed owners/seams remain."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time
from scipy.sparse import coo_matrix,diags,csr_matrix
from scipy.optimize import least_squares
P0=Path('../../work0900/results/material-admm0900.py')
exec(P0.read_text().split('def solve_part(')[0])
OUT=Path('../../work0930/results');OLD=Path('../../work0900/results')
q=np.load(OLD/'material-pixel-guard-7-4-0900.npz');raw=orig.copy();raw[q['index']]=q['position'];cur=raw.astype(float)/S
z=np.load(OUT/'joint-constraints0930.npz');assert str(z['priorSHA'])==H(raw.tobytes());pin=fix.copy();pin[z['hold']]=True
I=z['index'];C=z['coef'][:,:,None]*z['normal'][:,None,:];bound=z['bound'];valid=I>=0;I=np.maximum(I,0);C=np.where(valid[:,:,None],C,0)
name=sys.argv[1];q=np.load(OUT/name);whole=orig.copy();whole[q['index']]=q['position'];y=whole.astype(float)/S
f=Ffull;x=rest;n=len(x);Q,ar=basis(x,f);sold=np.linalg.svd(jgrad(cur,f,Q),compute_uv=False);oldbad=(sold[:,0]>2)|(sold[:,1]<.5)
e=np.unique(np.sort(f[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);le=N(x[e[:,1]]-x[e[:,0]])
def summary(y):
 sv=np.linalg.svd(jgrad(y,f,Q),compute_uv=False);bb=(sv[:,0]>2)|(sv[:,1]<.5);A=sv[:,0]*sv[:,1];er=N(y[e[:,1]]-y[e[:,0]])/le;rv=np.maximum(bound-np.einsum('rkd,rkd->r',(y-cur)[I],C),0);return {'directionBad':int(bb.sum()),'addedDirection':int((bb&~oldbad).sum()),'removedDirection':int((oldbad&~bb).sum()),'edgeBad':int(((er<.5)|(er>2)).sum()),'areaBad':int(((A<.5)|(A>2)).sum()),'contactResidualMaxMm':float(rv.max()),'contactGT001':int((rv>.001).sum())},sv,bb,A,er,rv
before,sv,bb,A,er,rv=summary(y);print('before',before,flush=True)
# seed with actual strict failures, not every old failed face; also rows
# with non-negligible numerical residual.
seed=np.unique(np.r_[f[(bb&~oldbad)|(A<.5)|(A>2)].ravel(),e[(er<.5)|(er>2)].ravel(),I[rv>2e-5][valid[rv>2e-5]]])
seed=seed[~pin[seed]];print('seed',len(seed),flush=True)
records=[]
for radius in [1,2,3,4]:
 s0=seed.copy()
 for i in range(radius):s0=np.unique(np.r_[s0,e[np.isin(e,s0).any(1)].ravel()])
 # allow relative paired neighbor endpoints to move, not merely constrain
 # a changed vertex against its fixed prior contact neighbor.
 rows0=np.isin(I,s0)&valid
 aug=np.unique(I[rows0.any(1)][valid[rows0.any(1)]])
 if radius>=2:s0=np.unique(np.r_[s0,aug])
 ids=s0[~pin[s0]];nd=len(ids)*3;mi=np.full(n,-1,int);mi[ids]=np.arange(len(ids));fi=np.flatnonzero(np.isin(f,ids).any(1));ei=np.flatnonzero(np.isin(e,ids).any(1));ci=np.flatnonzero((np.isin(I,ids)&valid).any(1));ff=f[fi];ee=e[ei];ii=I[ci];cc=C[ci];bc=bound[ci];q=Q[fi];ar0=ar[fi];le0=le[ei]
 low=np.where(oldbad[fi]&(sv[fi,1]<.5),np.minimum(.501,sold[fi,1]),.501);high=np.where(oldbad[fi]&(sv[fi,0]>2),np.maximum(1.999,sold[fi,0]),1.999)
 print('support',radius,len(ids),'faces',len(ff),'edges',len(ee),'rows',len(ii),flush=True)
 if not len(ids) or len(ids)>16000:continue
 def calc(d):
  v=y.copy();v[ids]+=d.reshape(-1,3);J=jgrad(v,ff,q);U,s,V=np.linalg.svd(J,full_matrices=False);u=v[ee[:,1]]-v[ee[:,0]];ln=N(u);rat=ln/le0;A=s[:,0]*s[:,1];cv=np.einsum('rkd,rkd->r',(v-cur)[ii],cc);return v,U,s,V,u,ln,rat,A,cv
 def clip(a,l,h):return np.minimum(a-l,0)+np.maximum(a-h,0)
 def fun(d):
  v,U,s,V,u,ln,er,A,cv=calc(d);return np.r_[np.maximum(s[:,0]-high,0),np.minimum(s[:,1]-low,0),clip(A,.501,1.999),clip(er,.501,1.999),np.minimum(cv-bc,0)*30,d*.003]
 def jac(d):
  v,U,s,V,u,ln,er,A,cv=calc(d);nf=len(ff);ne=len(ee);nc=len(ii);g0=np.einsum('fd,fk,fkj->fjd',U[:,:,0],V[:,0,:],q);g1=np.einsum('fd,fk,fkj->fjd',U[:,:,1],V[:,1,:],q);ga=s[:,1,None,None]*g0+s[:,0,None,None]*g1;ge=u/np.maximum(ln[:,None],1e-30)/le0[:,None];rs=[];cs=[];vs=[]
  def app(a,g,off):
   good=mi[a]>=0;idx=np.flatnonzero(good)
   for j in range(3):rs.extend(idx+off);cs.extend(mi[a[good]]*3+j);vs.extend(g[good,j])
  for j in range(3):
   app(ff[:,j],g0[:,j]*(s[:,0]>high)[:,None],0);app(ff[:,j],g1[:,j]*(s[:,1]<low)[:,None],nf);app(ff[:,j],ga[:,j]*((A<.501)|(A>1.999))[:,None],2*nf)
  ge*=((er<.501)|(er>1.999))[:,None];app(ee[:,0],-ge,3*nf);app(ee[:,1],ge,3*nf)
  active=(cv<bc)
  for j in range(4):app(ii[:,j],cc[:,j]*active[:,None]*30,3*nf+ne)
  rs.extend(np.arange(nd)+3*nf+ne+nc);cs.extend(np.arange(nd));vs.extend([.003]*nd)
  return csr_matrix((vs,(rs,cs)),shape=(3*nf+ne+nc+nd,nd))
 d=np.zeros(nd)
 for cap in [.015,.04,.12]:
  t=time.monotonic();opt=least_squares(fun,np.clip(d,-cap,cap),jac=jac,bounds=(-cap,cap),max_nfev=65,ftol=1e-8,gtol=1e-8,xtol=1e-8);d=opt.x;v=y.copy();v[ids]+=d.reshape(-1,3);v=(v*S).astype('<f4').astype(float)/S;assert np.array_equal(v[pin],y[pin]);m,*_=summary(v);row={**m,'radius':radius,'nodes':len(ids),'cap':cap,'maxLocalMm':float(N(v-y).max()),'sec':time.monotonic()-t};records.append(row);print(json.dumps(row),flush=True)
  if m['addedDirection']==m['edgeBad']==m['areaBad']==0 and m['contactResidualMaxMm']<.001:break
 else:continue
 break
vf=(v*S).astype('<f4');assert np.array_equal(vf[fix],raw[fix]);j=np.flatnonzero(np.any(vf!=orig,1));p=OUT/('repair-'+name);np.savez_compressed(p,index=j.astype('<u4'),position=vf[j],latCount=nlat);(OUT/('repair-'+name.removesuffix('.npz')+'.json')).write_text(json.dumps({'scope':'Joint local shape/relative guard repair, independently audit geometry.','before':before,'rows':records,'out':p.name,'sha':H(p.read_bytes()),'releaseReady':False},indent=2))
