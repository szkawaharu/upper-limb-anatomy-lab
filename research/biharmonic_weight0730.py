"""Bounded volume biharmonic attachment field, source-only. Exact original proxy pins; no pose-adjusted weights. Independent material diagnostics."""
import numpy as np,json,hashlib
from pathlib import Path as P
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve
from scipy.spatial.transform import Rotation
D=P('recovery1229-0730');A=P('recovery1229-0700/procedural');s=.00555
# Load reusable definitions before its experiment loop.
src=(D/'volume_weight_dqs0730.py').read_text();exec(compile(src[:src.index('rows=[]')],'volume field functions','exec'))
rows=[]
def bounded(H,fixed,target):
 n=len(target);w=target.copy();lo=1e-6;hi=1-lo;active=fixed.copy();low=np.zeros(n,bool);high=np.zeros(n,bool);trace=[]
 for it in range(40):
  free=~active
  w[free]=spsolve(H[free][:,free],-(H[free][:,active]@w[active]))
  # primal clipping adds active constraints; release wrong-signed multipliers.
  newlow=free&(w<lo);newhigh=free&(w>hi)
  low|=newlow;high|=newhigh;w[newlow]=lo;w[newhigh]=hi;active=fixed|low|high
  if not(newlow.any() or newhigh.any()):
   grad=H@w;badl=low&(grad<-1e-7);badh=high&(grad>1e-7)
   if not(badl.any()or badh.any()):
    trace.append({'it':it,'active':int((low|high).sum()),'converged':True});return w,trace
   low&=~badl;high&=~badh;active=fixed|low|high
  trace.append({'it':it,'active':int((low|high).sum()),'added':int(newlow.sum()+newhigh.sum())})
 raise RuntimeError('bounded active set failed')
for variant in ['boundary','volume20']:
 z=np.load(D/'tetra'/f'{variant}-tets.npz');X=z['nodesMm'];E=z['elements'].astype(int);B=z['tetBoundaryIndices'];idx=z['sourceBoundaryIndices'];assert np.max(abs(X[B]-V[idx]))<1e-8
 s2t=np.empty(len(V),int);s2t[idx]=B;tag=np.zeros(len(X),int);tag[s2t[O]]=1;tag[s2t[I]]=2
 d=jac(X,E);vol=abs(d)/6;Xe=np.stack([X[E[:,j]]-X[E[:,0]]for j in [1,2,3]],axis=2);g0=np.linalg.inv(Xe);g=np.concatenate([-g0.sum(1)[:,None,:],g0],axis=1);K0=vol[:,None,None]*np.einsum('nik,njk->nij',g,g);rr=np.broadcast_to(E[:,:,None],K0.shape).ravel();cc=np.broadcast_to(E[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(X),len(X))).tocsr()
 mass=np.zeros(len(X));np.add.at(mass,E.ravel(),np.repeat(vol/4,4));H=(K@diags(1/np.maximum(mass,1e-10))@K).tocsr()
 for lam in [.002,.02]:
  mat=H+lam*K;target=np.zeros(len(X));target[tag==2]=1
  try:w,trace=bounded(mat,tag>0,target)
  except RuntimeError as ex:rows.append({'variant':variant,'lambda':lam,'error':str(ex)});continue
  assert np.all(w[tag==1]==0)&np.all(w[tag==2]==1)&np.all((w[tag==0]>0)&(w[tag==0]<1))
  print('FIELD',variant,lam,trace[-1],flush=True);np.savez_compressed(D/f'{variant}-biharmonic-{lam}-field.npz',weights=w)
  for fr in R['frames']:
   e=fr['elev'];b=fr['meta']['bones'];C=dqs(X,w,b['scapula'],b['humerus']);Y=C[s2t];base=np.fromfile(D/f'{e}-teresMinor-harmonic-dqs.f32','<f4').reshape(-1,3).astype(float)/s
   assert norm(Y[pin]-base[pin]).max()<.00004
   y=(Y*s).astype('<f4');y[pin]=(base[pin]*s).astype('<f4');C[s2t]=y.astype(float)/s
   j=jac(C,E)/d;bad=(j<.95)|(j>1.05);ar,ed=geom(C[s2t]);ar/=a0;ed/=e0
   row={'variant':variant,'lambda':lam,'elev':e,'tetra':len(E),'nonpositive':int((j<=0).sum()),'minJ':float(j.min()),'maxJ':float(j.max()),'volumeBandBad':int(bad.sum()),'volumeFractionOutside':float(vol[bad].sum()/vol.sum()),'totalVolumeRatio':float((j*vol).sum()/vol.sum()),'areaBad':int(((ar<.5)|(ar>2)).sum()),'edgeBad':int(((ed<.5)|(ed>2)).sum()),'exactPins':bool(np.array_equal(y[pin],(base[pin]*s).astype('<f4'))),'fieldTrace':trace}
   if variant=='volume20':
    f=D/f'{e}-minor-biharmonic-{lam}.f32';f.write_bytes(y.tobytes());row['surfaceSHA']=hashlib.sha256(y.tobytes()).hexdigest();np.savez_compressed(D/f'{e}-minor-biharmonic-{lam}-nodes.npz',nodesMm=C)
   rows.append(row);print(json.dumps({k:v for k,v in row.items()if k!='fieldTrace'}),flush=True)
 (D/'biharmonic-weight.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
