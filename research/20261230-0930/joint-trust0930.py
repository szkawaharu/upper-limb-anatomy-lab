"""Joint source-metric material/contact ADMM at the exact guarded 87° pose.
All movable native components solve simultaneously. Pair constraints copy their
endpoint displacements and use a convex halfspace projection on the *relative*
motion, permitting common translation unlike fixed world separating planes.
Original owner and seam supports retained. Numerical proposal only."""
from pathlib import Path
import numpy as np,json,hashlib,sys,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
P0=Path('../../work0900/results/material-admm0900.py')
exec(P0.read_text().split('def solve_part(')[0])
SCOPE='Coupled source-metric ADMM with explicit local trust balls around validated static shape, shared relative contact constraints, exact owner pins.'; OUT=Path('../../work0930/results');OLD=Path('../../work0900/results')
q=np.load(OLD/'material-pixel-guard-7-4-0900.npz');raw=orig.copy();raw[q['index']]=q['position'];cur=raw.astype(float)/S
z=np.load(OUT/'joint-constraints0930.npz');assert str(z['priorSHA'])==H(raw.tobytes());pin=fix.copy();pin[z['hold']]=True
mode=sys.argv[1]if len(sys.argv)>1 else 'relative';steps=int(sys.argv[2])if len(sys.argv)>2 else 128;lam=float(sys.argv[3])if len(sys.argv)>3 else .0015;rho=float(sys.argv[4])if len(sys.argv)>4 else 1.;radius=float(sys.argv[5])if len(sys.argv)>5 else 1.5
# Keep the full fixed source supports, solve only movable surface components.
movparts=np.array([0,7,8,9,10]);active=np.isin(labs,movparts);ii=np.flatnonzero(active);mp=np.full(len(rest),-1,int);mp[ii]=np.arange(len(ii));n=len(ii);y=cur[ii];x=rest[ii];pin=pin[ii];f=mp[Ffull[(active[Ffull]).all(1)]];part=labs[ii];assert f.min()>=0
Q,ar=basis(x,f);fpart=part[f[:,0]];assert np.all(part[f]==fpart[:,None])
# corrected old source target for 7, other components only target current
# pose in first joint experiment; material constraints may move them jointly.
t0=np.load(OLD/'nearest-pin-target-lat70900.npz')['target'].astype(float);w0=np.load(D/'v59Lat-stock-map0800.npz');a0=np.clip(1-w0['stockWeight']/.12,0,1);a0=a0*a0*(3-2*a0)*np.clip((.8-w0['distance'])/.4,0,1)
tar=y.copy();ta=part==7;origids=ii[ta];tar[ta]=cur[origids]+(t0[origids]-cur[origids])*a0[origids,None];aw=np.zeros(n);aw[ta]=a0[origids]
# Source metric gradient stiffness for all faces, consistent with prior solver.
lengths=N(x[f]-x[f[:,[1,2,0]]]);aspect=lengths.max(1)**2/(2*ar);w=ar*np.minimum(1,80/np.maximum(aspect,1));rows=np.repeat(np.arange(len(f)*2),3);cols=np.repeat(f[:,None,:],2,axis=1).ravel();Dg=coo_matrix((Q.ravel(),(rows,cols)),shape=(2*len(f),n)).tocsr();w2=np.repeat(w,2);K=Dg.T@diags(w2)@Dg
mass=np.maximum(np.bincount(f.ravel(),weights=np.repeat(ar/3,3),minlength=n),1e-6)
# each copy projected separately, with fixed/held displacements removed
iz=z['index'];coef=z['coef'];nor=z['normal'];bound=z['bound'];valid=iz>=0;ix=mp[np.maximum(iz,0)];valid&=(ix>=0)&~pin[np.maximum(ix,0)];coef=np.where(valid,coef,0.);ix=np.where(valid,ix,0);usable=valid.any(1);ix=ix[usable];coef=coef[usable];nor=nor[usable];bound=bound[usable];valid=valid[usable]
C=coef[:,:,None]*nor[:,None,:];norm2=np.einsum('rkd,rkd->r',C,C);assert (norm2>0).all()
counts=np.bincount(ix.ravel(),weights=valid.ravel(),minlength=n)
# Weight copies by endpoint degree so duplicate near constraints do not
# effectively lock contacts. Common row weight leaves exact projection simple.
rowrho=rho*np.maximum(.025,np.sum(np.where(valid,np.maximum(mass[ix],.05)/np.maximum(counts[ix],1),0),1)/valid.sum(1))
rho4=rowrho[:,None]*valid;diag=np.bincount(ix.ravel(),weights=rho4.ravel(),minlength=n)
# per-point data terms in source mass measure
delta=tar-y;tar=y+delta*np.minimum(1.,radius/np.maximum(N(delta),1e-20))[:,None];mu=.003;data=mass*(mu+lam*aw);dt=mass[:,None]*(mu*y+lam*aw[:,None]*tar)
ballrho=np.maximum(mass*.75,.08)*rho;A=K+diags(data+diag+ballrho);free=np.flatnonzero(~pin);fi=np.flatnonzero(pin);lu=splu(A[free][:,free].tocsc());rhsfix=A[free][:,fi]@y[fi];basecontact=(diag+ballrho)[:,None]*y
# volume correction uses same stiffness metric, independently for each component
groups=[]
for k in movparts:
 ff0=f[fpart==k];ctr=x[np.unique(ff0)].mean(0);J0=jgrad(y,ff0,Q[fpart==k]);sig0=np.linalg.svd(J0,compute_uv=False);srcV=measures(x,x,ff0,Q[fpart==k],ar[fpart==k],ctr)[0]['volume'];recV=measures(x,y,ff0,Q[fpart==k],ar[fpart==k],ctr)[0]['volume'];groups.append((int(k),ff0,ctr,srcV,recV))
sold=np.linalg.svd(jgrad(y,f,Q),compute_uv=False);oldbad=(sold[:,0]>2)|(sold[:,1]<.5);srcArea=ar*2
# full direction/area bands, or relative no-worsening target for old failed faces
# (independent diagnostics still report original bands, never pass old failures).
def pproject(s,phase):
 if mode=='strict':return proj(s,False,0.)
 # move old directional violation gradually toward band, preserving all
 # previously good faces; lower/upper source bounds are per face.
 hi=np.maximum(1.985,sold[:,0]*(1-phase)+1.985*phase)
 lo=np.minimum(.515,sold[:,1]*(1-phase)+.515*phase)
 t=np.clip(s,lo[:,None],hi[:,None]);p=t[:,0]*t[:,1];corr=np.sqrt(np.clip(p,.515,1.985)/p);t=np.clip(t*corr[:,None],lo[:,None],hi[:,None]);p=t[:,0]*t[:,1]
 m=p<.515;t[m,0]=np.maximum(t[m,0],.515/t[m,1]);m=p>1.985;t[m,1]=np.minimum(t[m,1],1.985/t[m,0]);return t
def vgrad(v,ff0,ctr):
 t=v[ff0]-ctr;g=np.zeros_like(v)
 for j in range(3):np.add.at(g,ff0[:,j],np.cross(t[:,(j+1)%3],t[:,(j+2)%3])/6)
 g[pin]=0;return float(np.einsum('ij,ij->i',t[:,0],np.cross(t[:,1],t[:,2])).sum()/6),g
def evalpos(d):
 a=np.einsum('rkd,rkd->r',d[ix],C);return np.maximum(bound-a,0.)
def scatter(v):
 v=v*rho4[:,:,None];return np.column_stack([np.bincount(ix.ravel(),weights=v[:,:,j].ravel(),minlength=n)for j in range(3)])
def export(v,it,phase):
 fv=(v*S).astype('<f4').astype(float)/S;fv[pin]=y[pin];s=np.linalg.svd(jgrad(fv,f,Q),compute_uv=False);area=N(np.cross(fv[f[:,1]]-fv[f[:,0]],fv[f[:,2]]-fv[f[:,0]]))/srcArea;edges=N(fv[f]-fv[f[:,[1,2,0]]])/N(x[f]-x[f[:,[1,2,0]]]);bad=(s[:,0]>2)|(s[:,1]<.5)
 per=[]
 for k,ff0,ctr,sv,dv in groups:
  g=fpart==k;a=part==k
  v0,_=vgrad(fv,ff0,ctr);per.append({'part':k,'directionBad':int(bad[g].sum()),'addedDirection':int((bad&~oldbad)[g].sum()),'removedDirection':int((~bad&oldbad)[g].sum()),'edgeBad':int(((edges[g]<.5)|(edges[g]>2)).sum()),'areaBad':int(((area[g]<.5)|(area[g]>2)).sum()),'volumeRatio':v0/sv,'moveMaxMm':float(N(fv[a]-y[a]).max())})
 viol=evalpos(fv-y);r={'it':it,'phase':phase,'mode':mode,'rho':rho,'lambda':lam,'rows':len(ix),'relativeRows':int((valid.sum(1)>1).sum()),'directionBad':int(bad.sum()),'addedDirection':int((bad&~oldbad).sum()),'removedDirection':int((~bad&oldbad).sum()),'edgeBad':int(((edges<.5)|(edges>2)).sum()),'areaBad':int(((area<.5)|(area>2)).sum()),'maxContactResidualMm':float(viol.max()),'contactResidualGT01':int((viol>.01).sum()),'contactResidualGT001':int((viol>.001).sum()),'trustRadiusMm':radius,'maxIncrementMm':float(N(fv-y).max()),'seconds':time.monotonic()-start,'parts':per}
 print(json.dumps({k:v for k,v in r.items()if k!='parts'}),flush=True)
 whole=raw.copy();whole[ii]=(fv*S).astype('<f4');assert np.array_equal(whole[fix],raw[fix]);j=np.flatnonzero(np.any(whole!=orig,1));p=OUT/f'joint-trust-{radius:g}-{mode}-{lam:g}-{rho:g}-{it}0930.npz';np.savez_compressed(p,index=j.astype('<u4'),position=whole[j],latCount=nlat);r.update({'file':p.name,'SHA':H(p.read_bytes())});records.append(r);(OUT/f'joint-trust-{radius:g}-{mode}-{lam:g}-{rho:g}0930.json').write_text(json.dumps({'scope':SCOPE,'rows':records,'releaseReady':False},indent=2))
print('mesh',n,'faces',len(f),'fixed',int(pin.sum()),'constraints',len(ix),'degree',counts.max(),'initial bad',int(oldbad.sum()),'mass',np.quantile(mass,[.0,.5,.95,1]),'diag',np.quantile(diag,[0,.5,.95,1]),flush=True)
x0=y.copy();du=np.zeros((len(f),3,2));pu=np.zeros(C.shape);pz=np.zeros(C.shape);bz=np.zeros_like(y);bu=np.zeros_like(y);records=[];start=time.monotonic();vgcache=[]
for it in range(steps):
 phase=min(.65,.08+.57*(it+1)/max(1,steps*.7))
 J=jgrad(x0,f,Q);U,sv,V=np.linalg.svd(J+du,full_matrices=False);svproj=pproject(sv,phase);Jp=(U*svproj[:,None,:])@V
 rhs=Dg.T@(w2[:,None]*(Jp-du).transpose(0,2,1).reshape(-1,3))+dt+basecontact+scatter(pz-pu)+ballrho[:,None]*(bz-bu)
 zz=y.copy();zz[free]=lu.solve(rhs[free]-rhsfix)
 # groups are disjoint, so independent volume rank-one updates.
 if it%6==0:
  vgcache=[]
  for k,ff0,ctr,srcV,targetV in groups:
   volume,g=vgrad(x0,ff0,ctr);d=np.zeros_like(zz);d[free]=lu.solve(g[free]);den=float((d*g).sum());vgcache.append((g,d,den))
 for (_,ff0,ctr,_,targetV),(g,d,den) in zip(groups,vgcache):
  tri=x0[ff0]-ctr;volume=float(np.einsum('ij,ij->i',tri[:,0],np.cross(tri[:,1],tri[:,2])).sum()/6)
  want=targetV-volume-float(((zz-x0)*g).sum());zz+=d*want/max(den,1e-20)
 x0=.12*x0+.88*zz;x0[pin]=y[pin];du+=.85*(jgrad(x0,f,Q)-Jp)
 pv=(x0-y)[ix];pv=np.where(valid[:,:,None],pv,0.);v=pv+pu;cc=np.maximum(bound-np.einsum('rkd,rkd->r',v,C),0)/norm2;pz=v+cc[:,None,None]*C;pu+=.85*(pv-pz); b=x0-y+bu;bz=b*np.minimum(1.,radius/np.maximum(N(b),1e-20))[:,None];bu+=.85*(x0-y-bz);bu[pin]=0;bz[pin]=0
 if it+1 in [1,4,16,32,64,96,128,192,256,384,steps]:export(x0,it+1,phase)
