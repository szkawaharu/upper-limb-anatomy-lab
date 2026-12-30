"""Compose the previous exact 6-mm common scapular partial curl with the
new conforming five-source mesh. Reuse identical source map, coefficients,
and Float32 round checkpoints; compare all original vertex bytes to
04:00 scap candidate. Research only, no publication."""
from pathlib import Path
import numpy as np,json,hashlib,importlib.util,shutil
D=Path('work0430/results');Q=Path('work0400/results');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();N=lambda a:np.linalg.norm(a,axis=-1)
sp=importlib.util.spec_from_file_location('common',Path('work0430/common-map0430.py'));cm=importlib.util.module_from_spec(sp);sp.loader.exec_module(cm);r=json.load(open(Q/'scapcurl-guard-6-4-30.json'));cen=np.array(r['centerMm']);rad=np.array(r['radiiMm']);co=[np.array(x['coefficients']).reshape(-1,3)for x in r['history']]
def scap(V,steps=12,roundEach=True,reverse=False):
 V=np.asarray(V,float)/S
 for coeff in (co[::-1]if reverse else co):
  def vel(Y,_):
   out=np.zeros_like(Y)
   for c,rad1,a in zip(cen,rad,coeff):
    if N(a)<1e-12:continue
    q=Y-c;L=N(q);i=.2*rad1;u=np.clip((L-i)/(rad1-i),0,1);w=1-u*u*u*(10-15*u+6*u*u);dw=-30*u*u*(1-u)*(1-u)/(rad1-i);g=np.divide(q,L[:,None],out=np.zeros_like(q),where=L[:,None]>0)*dw[:,None];out+=w[:,None]*a+.5*(np.sum(g*q,1)[:,None]*a-q*(g@a)[:,None])
   return out
  V=cm.rk(V,steps,lambda t:None,vel,reverse)
  if roundEach:V=(V*S).astype('<f4').astype(float)/S
 return V*S
def realmap(world):return scap(cm.realmap(world)).astype('<f4')
def cmap(world,n=24):return scap(cm.cmap(world,n),n,False)
if __name__=='__main__':
 rows=[];tag='conform1earscap'
 for k in cm.keys5:
  p=D/f'{k}-conform1ear';q=D/f'{k}-{tag}'
  X=np.fromfile(str(p)+'-rest.f64','<f8').reshape(-1,3);F=np.fromfile(str(p)+'-faces.u32','<u4').reshape(-1,3);Y0=np.fromfile(str(p)+'-posed.f32','<f4').reshape(-1,3);Y=scap(Y0).astype('<f4');Q0=np.fromfile(Q/f'{k}-scapcurl-guard-6-4-30.f32','<f4').reshape(-1,3);diff=N(Y[:len(Q0)].astype(float)-Q0.astype(float))/S;print(k,'replay original vertices',int(np.any(Y[:len(Q0)]!=Q0,1).sum()),float(diff.max(initial=0)),flush=True);assert np.array_equal(Y[:len(Q0)],Q0)
  for suf in ('-rest.f64','-faces.u32','-parents.u32','-bary.u16'):shutil.copyfile(str(p)+suf,str(q)+suf)
  Y.tofile(str(q)+'-posed.f32');E=np.unique(np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);er=N(Y[E[:,1]].astype(float)-Y[E[:,0]].astype(float))/N(X[E[:,1]]-X[E[:,0]]);ar=lambda z:N(np.cross(z[F[:,1]]-z[F[:,0]],z[F[:,2]]-z[F[:,0]]));rr=ar(Y.astype(float))/ar(X);eb=np.flatnonzero((er<.5)|(er>2));ab=np.flatnonzero((rr<.5)|(rr>2));par=np.fromfile(str(p)+'-parents.u32','<u4');row={'muscle':k,'tag':tag,'edgeBad':len(eb),'areaBad':len(ab),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(rr.min()),float(rr.max())],'badAreaParentIDs':np.unique(par[ab]).tolist(),'badAreaChildIDs':ab.tolist(),'badEdgeIDs':eb.tolist(),'originalPositionExact':True,'changedRefinedVertices':int(np.any(Y!=Y0,1).sum()),'maxMoveMm':float(N(Y.astype(float)-Y0.astype(float)).max()/S),'restSHA':H(X.tobytes()),'facesSHA':H(F.tobytes()),'posedSHA':H(Y.tobytes())};rows.append(row);print(row,flush=True)
 (D/f'{tag}-geometry0430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
