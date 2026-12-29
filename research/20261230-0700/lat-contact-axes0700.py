"""Source-oriented contact halfspaces for exact 87° native lat vs stock
serratus witnesses. Compare source-rest direction transported with
closest locally separating SAT direction. No shape change accepted here."""
import numpy as np,json,gzip,hashlib
from pathlib import Path
from scipy.optimize import linprog
S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest()
R=Path('research');D=Path('../results');P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'))
def read(k):
 f=m['files'][k];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];return np.frombuffer(b,dtype=f['dtype']).reshape(f['shape'])
X=read('sourceFloat32').astype(float)/S;F=read('faces').reshape(-1,3);idx=read('sourceIndex');pins=idx[read('pins')];sup=json.load(open(R/'20261229-2330/native-source-supports2330.json'));labels=np.load(R/'20261229-2330/native-lat-source2330.npz')['labels']
# Original coincident coordinates (seam groups) and anatomical owner pins held.
fixed=set(pins.tolist())
for lab,ids in sup.get('coincidentSourceCoordinates',{}).items():
 z=np.flatnonzero(labels==int(lab));fixed.update(z[np.array(ids,int)].tolist())
fixed=np.asarray(sorted(fixed),int);print('fixed including coincident',len(fixed))
S0=Path('/tmp/stock-native0700');r=json.load(open(S0/'receipt.json'));src=next(x for x in r['source']if x['id']=='v58Serratus')
def sr(k,dtype):
 f=src['files'][k];b=(S0/'reference'/f['name']).read_bytes();assert H(b)==f['sha'];return np.frombuffer(b,dtype).reshape(-1,3)
Y=sr('rest','<f4').astype(float)/S;G=sr('faces','<u4');a=next(x for x in r['poses']if x['angle']==87)['files']['v58Serratus'];v=(S0/a['name']).read_bytes();assert H(v)==a['sha'];Q=np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/S
L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3).astype(float)/S
z=json.load(gzip.open(R/'20261230-0630/lat-serratus-endpoints0630.json.gz'));pairs=np.asarray(next(x for x in z['rows']if x['angle']==87)['newPairs'],int);assert len(pairs)==4532
fi=F[pairs[:,0]];gj=G[pairs[:,1]];a=X[fi];b=Y[gj];c=L[fi];d=Q[gj]
def axes(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);v=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],1);ln=N(v);v=v/np.maximum(ln[:,:,None],1e-30);return np.concatenate([v,-v],1),np.concatenate([ln,ln],1)
def gap(A,B,n):
 o=A[:,0:1];return np.einsum('nvi,nki->nkv',A-o,n).min(2)-np.einsum('nvi,nki->nkv',B-o,n).max(2)
n0,nl=axes(a,b);g0=gap(a,b,n0);g0[nl<1e-12]=-np.inf;ix0=g0.argmax(1);ref=n0[np.arange(len(fi)),ix0];restgap=g0[np.arange(len(fi)),ix0];assert (restgap>0).all()
def frame(t):
 e=t[:,1]-t[:,0];e=e/np.maximum(N(e)[:,None],1e-30);n=np.cross(e,t[:,2]-t[:,0]);n=n/np.maximum(N(n)[:,None],1e-30);return np.stack([e,np.cross(n,e),n],2)
def transport(n,base,pose):return np.einsum('nij,nkj,nk->ni',frame(pose),frame(base),n)
rb=transport(ref,b,d);ra=transport(ref,a,c);rr=rb+ra;rr/=np.maximum(N(rr)[:,None],1e-30)
np_,lp=axes(c,d);nn=np.concatenate([np_,rb[:,None],ra[:,None],rr[:,None]],1);ln=np.concatenate([lp,np.ones((len(fi),3))],1);gg=gap(c,d,nn);gg[ln<1e-12]=-np.inf
align=np.einsum('nki,ni->nk',nn,rr);rr2=rr.copy();rr2[~np.isfinite(rr).all(1)]=rb[~np.isfinite(rr).all(1)]
results=[]
nodes=np.unique(fi);free=np.setdiff1d(nodes,fixed);print('in-witness nodes',len(nodes),'free',len(free),'pinned/seam',len(nodes)-len(free))
for strategy,threshold in [('unconstrained',-1.),('rest-aligned',.25),('strong-rest-aligned',.65),('transported-stock',None)]:
 if threshold is None:n=rb;g=gap(c,d,n[:,None])[:,0];al=np.einsum('ni,ni->n',n,rr)
 else:
  scores=gg.copy();scores[align<threshold]=-np.inf;j=scores.argmax(1);n=nn[np.arange(len(fi)),j];g=gg[np.arange(len(fi)),j];al=align[np.arange(len(fi)),j]
 assert np.isfinite(g).all()
 rhs=np.einsum('nvi,ni->nv',d,n).max(1)[:,None]-np.einsum('nvi,ni->nv',c,n)+.01
 # Per vertex feasibility with minimum uniform slack in directions. This is
 # not a full shape/contact solution; any remaining slack invalidates it.
 allids=fi.ravel();allrhs=rhs.ravel();alln=np.repeat(n,3,0);order=np.argsort(allids,kind='stable');allids=allids[order];allrhs=allrhs[order];alln=alln[order];start=np.searchsorted(allids,nodes);end=np.searchsorted(allids,nodes,side='right')
 disp=np.zeros_like(X);slack=[];maxfixed=0
 for node,j,k in zip(nodes,start,end):
  a1=alln[j:k];b1=allrhs[j:k]
  if node in fixed:
   maxfixed=max(maxfixed,float(b1.max(initial=0)));slack.append(max(float(b1.max()),0));continue
  # 3 signed shifts, scalar slack, 3 absolute value auxiliaries. Lexical
  # priority minimize missing separation then L1 displacement.
  M=np.c_[-a1,-np.ones(len(a1)),np.zeros((len(a1),3))];W=np.r_[M,np.c_[np.eye(3),np.zeros(3),-np.eye(3)],np.c_[-np.eye(3),np.zeros(3),-np.eye(3)]]
  bb=np.r_[-b1,np.zeros(6)];opt=linprog([0,0,0,1000,1,1,1],A_ub=W,b_ub=bb,bounds=[(-6,6)]*3+[(0,None)]+[(0,None)]*3,method='highs');assert opt.success
  disp[node]=opt.x[:3];slack.append(float(opt.x[3]))
 md=N(disp[nodes]);s=np.array(slack);row={'strategy':strategy,'alignmentQuantile':np.quantile(al,[0,.1,.5,.9,1]).tolist(),'posedGapQuantileMm':np.quantile(g,[0,.1,.5,.9,1]).tolist(),'perNodeSlackPositive':int((s>1e-6).sum()),'maxSlackMm':float(s.max()),'fixedMaxViolationMm':maxfixed,'nodeMoveQuantileMm':np.quantile(md,[0,.5,.9,.99,1]).tolist()};results.append(row);print(row,flush=True)
 np.savez_compressed(D/f'lat-contact-{strategy}0700.npz',pairs=pairs,latNodes=fi,serratusNodes=gj,axes=n,required=rhs,displ=disp,locked=fixed,contactNodes=nodes,slack=s)
(D/'lat-contact-axes0700.json').write_text(json.dumps({'scope':__doc__,'witnessPairs':len(pairs),'contactNodes':len(nodes),'free':len(free),'results':results,'releaseReady':False},indent=2))
