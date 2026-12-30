"""Numerical source-surface Taylor and Bernstein interval enclosure for the compact common scalar
chart. Cubic base via long-double Bernstein, local Wendland bumps via exact
algebraic screw directional derivative and conservative radius/linear
interval bounds. Includes subdivision and sampled determinant witnesses.
Not rigorous directed-rounding/interval arithmetic or tissue/angle proof."""
from pathlib import Path
import numpy as np,json,sys
src=Path('work0500/chart-bernstein0500.py').read_text();exec(compile(src[:src.index('rows=[]')],'bernstein-base','exec'))
old=O;O=Path('work0530/results');tag=sys.argv[1];local=json.load(open(O/(tag+'.json')));centers=np.array(local['centersMm'],np.longdouble);radii=np.array(local['radiiMm'],np.longdouble);coeff=np.array(local['coefs'],np.longdouble);m=coeff!=0;centers=centers[m];radii=radii[m];coeff=coeff[m]
baseline=json.load(open(old/'chart-bernstein0500.json'));eps=np.longdouble('0.015')
def screw(a):
 b=next(q['bones']['scapula']for q in rig0['stockFrames']if q['angle']==a and q['yaw']==315);r0=np.array(b['rest'])/S;p=np.array(b['p'])/S;om=Rotation.from_quat(b['q']).as_rotvec();d=p-r0;th=np.linalg.norm(om);K=np.array([[0,-om[2],om[1]],[om[2],0,-om[0]],[-om[1],om[0],0.]]);K2=K@K;V=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;return np.cross(om.astype(np.longdouble),centers-r0.astype(np.longdouble))+np.linalg.solve(V,d).astype(np.longdouble)
def affected(T):
 lo=T.min(1);hi=T.max(1);out=np.zeros(len(T),bool)
 for c,r in zip(centers,radii):
  d=np.maximum(np.maximum(lo-c,c-hi),0);out|=np.sum(d*d,1)<(r+reserve)**2
 return out
def localbound(T,angle,u):
 q=np.einsum('bk,nkj->nbj',bary,T);raw,dr=eval(q.reshape(-1,3),angle);raw=raw.reshape(len(T),-1);dr=dr.reshape(len(T),-1);rc=raw@I.T;dc=dr@I.T;lo=rc.min(1)-reserve;hi=rc.max(1)+reserve;dlo=dc.min(1)-reserve;dhi=dc.max(1)+reserve
 boxlo=T.min(1);boxhi=T.max(1);mid=T.mean(1);rel=T-mid[:,None,:];h2=np.max(np.sum(rel*rel,2),axis=1)
 lp=np.zeros(len(T),np.longdouble);lq=lp.copy();gp=np.zeros((len(T),3),np.longdouble);gq=gp.copy();Hp=lp.copy();Hq=lp.copy()
 plo=lp.copy();phi=lp.copy();qlo=lp.copy();qhi=lp.copy()
 # dot(X-C,u(X)) = dot(X-C,u(C)) identically since u is rigid
 # angular velocity plus translation; bound dot at three triangle vertices.
 for c,r,w,uc in zip(centers,radii,coeff,u):
  D=np.maximum(np.maximum(boxlo-c,c-boxhi),0);rmin=np.sqrt(np.sum(D*D,1))/r;ix=np.flatnonzero(rmin<1+reserve)
  if not len(ix):continue
  v=T[ix]-c;rmax=np.sqrt(np.max(np.sum(v*v,2),axis=1))/r
  a=np.clip(rmin[ix]-reserve,0,1);b=np.clip(rmax+reserve,0,1);ph=lambda a:(1-a)**4*(1+4*a)
  p0=w*ph(b);p1=w*ph(a);plo[ix]+=np.minimum(p0,p1);phi[ix]+=np.maximum(p0,p1)
  dot=np.sum(v*uc,2);d0=dot.min(1)-reserve;d1=dot.max(1)+reserve;f0=-20*w*(1-a)**3/(r*r);f1=-20*w*(1-b)**3/(r*r);z=np.stack([f0*d0,f0*d1,f1*d0,f1*d1]);qlo[ix]+=z.min(0);qhi[ix]+=z.max(0)
  # analytic center value and gradient, and conservative Hessian norm.
  dd0=mid[ix]-c;L=np.sqrt(np.sum(dd0*dd0,1));rho=L/r;fmid=np.clip(1-rho,0,1);dv=np.sum(dd0*uc,1);kk=-20*w/(r*r);lp[ix]+=w*fmid**4*(1+4*np.minimum(rho,1));gp[ix]+=kk*fmid[:,None]**3*dd0;lq[ix]+=kk*fmid**3*dv
  unit=np.divide(dd0,L[:,None],out=np.zeros_like(dd0),where=L[:,None]>0)
  gq[ix]+=kk*(fmid[:,None]**3*uc[None,:]-3*fmid[:,None]**2*dv[:,None]*unit/r)
  fmax=1-a;rhoMax=np.minimum(b,1)
  Hp[ix]+=abs(kk)*(fmax**3+3*rhoMax*fmax**2)
  # q=kk*(1-rho)^3 dot(X-C,u(C)); radial singularity cancels with linear dot.
  Hq[ix]+=abs(kk)*np.sqrt(np.sum(uc*uc))/r*(np.maximum(6*fmax*rhoMax,3*fmax**2)+6*fmax**2)
  pt=q[ix]-c;dd=np.sqrt(np.sum(pt*pt,2))/r;f=np.clip(1-dd,0,1);raw[ix]+=w*f**4*(1+4*np.minimum(dd,1));dr[ix]+=-20*w*f**3/(r*r)*np.sum(pt*uc,2)
 dp=np.sum(rel*gp[:,None,:],2);dq=np.sum(rel*gq[:,None,:],2)
 lo+=np.maximum(plo,lp+dp.min(1)-.5*Hp*h2-reserve);hi+=np.minimum(phi,lp+dp.max(1)+.5*Hp*h2+reserve)
 dlo+=np.maximum(qlo,lq+dq.min(1)-.5*Hq*h2-reserve);dhi+=np.minimum(qhi,lq+dq.max(1)+.5*Hq*h2+reserve)
 fm=facmax(lo-reserve,hi+reserve)+reserve;lower=1+np.minimum(dlo,0)*fm-reserve;upper=1+np.maximum(dhi,0)*fm+reserve;sample=1+actualfac(raw)*dr
 return lower,upper,sample.min(1),sample.max(1)
rows=[]
for angle in (30,60,90,135):
 u=screw(angle)
 for k in keys:
  X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(np.longdouble)/np.longdouble(str(S));F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);T=X[F];m=affected(T);ids=np.flatnonzero(m);T=T[m];n=len(ids);fail=set();pending=set();oldrow=next(x for x in baseline['rows']if x['angle']==angle and x['muscle']==k);assert not oldrow['sampleViolationParentIDs'] and not oldrow['unresolvedParentIDs'];glo=oldrow['lowerBoundProvenCells'];ghi=oldrow['upperBoundProvenCells'];hist=[]
  for depth in range(7):
   if not len(T):break
   out=[localbound(T[i:i+600],angle,u)for i in range(0,len(T),600)];lo,hi,sm,sx=[np.concatenate([q[j]for q in out])for j in range(4)];good=(lo>=.5)&(hi<=2);bad=(sm<.5)|(sx>2);fail.update(map(int,ids[bad]));keep=~good&~bad
   if good.any():glo=min(glo,float(lo[good].min()));ghi=max(ghi,float(hi[good].max()))
   hist.append({'depth':depth,'cells':len(T),'boundedCells':int(good.sum()),'sampleBadCells':int(bad.sum()),'unresolvedCells':int(keep.sum()),'unresolvedParentCount':int(len(np.unique(ids[keep])))})
   print('depth',angle,k,depth,len(T),int(good.sum()),int(bad.sum()),int(keep.sum()),flush=True)
   if depth==6 or int(keep.sum())>35000:pending=set(map(int,ids[keep]));break
   T=split(T[keep]);ids=np.tile(ids[keep],4)
  row={'angle':angle,'muscle':k,'originalFaces':len(F),'affectedOriginalFaces':n,'boundedOriginalFaces':len(F)-len(fail|pending),'sampleViolationParentIDs':sorted(fail),'unresolvedParentIDs':sorted(pending),'lowerBoundProvenCells':glo,'upperBoundProvenCells':ghi,'history':hist};rows.append(row);print(angle,k,'affected',n,'bounded',row['boundedOriginalFaces'],'bad',len(fail),'unresolved',len(pending),glo,ghi,flush=True)
  (O/(tag+'-surface-taylor0530.json')).write_text(json.dumps({'scope':__doc__,'tag':tag,'reserve':float(reserve),'rows':rows,'releaseReady':False},indent=2))
