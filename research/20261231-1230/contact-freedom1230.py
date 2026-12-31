"""Diagnose paired exact mixed source-parent contact witnesses by fine
chart owner-nullspace freedom and unchanged stock binding endpoint proxy.
A near-zero nullspace row is a numerical constraint on this lattice only,
not a proof of anatomy or global impossibility. No pin/shape modification."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,importlib.util
P=Path('../grid1200');W=Path('../grid1230');R=Path('/tmp/stock-component1000');H=lambda b:hashlib.sha256(b).hexdigest()
s=importlib.util.spec_from_file_location('mat','research/20261231-1000/component-material1000.py');mat=importlib.util.module_from_spec(s);s.loader.exec_module(mat);p=mat.p;g=p.g;group=g.grp.copy();g.grp=np.zeros_like(g.grp);sr=json.load(open(R/'receipt.json'));rows=[]
for m in ['fixed','slide']:
 label=f'commoncoarsecover-{m}-h12-p000-w5';D=P/(label+'-part');q=json.load(open(D/'receipt.json'));X=np.fromfile(D/f'{m}-source-mm.bin','<f8').reshape(-1,3);assert H(X.tobytes())==q['sourceMmSHA'];lo,n,node,ix,pin,po,support,V,d,info=p.constraint(0,m,12,(0,0,0),90)
 j,w=g.weights(X,lo,n,12);ind=np.full(len(node),-1,int);ind[support]=np.arange(len(support));ii=ind[j];mask=ii>=0;k=np.maximum(ii,0);G=V.T@V;free=np.maximum(np.sum(w*w,axis=1)-np.einsum('ni,nij,nj->n',w*mask,G[k[:,:,None],k[:,None,:]],w*mask),0)
 for rec in sr['source']:
  n0=rec['id']
  if n0=='v59Lat':continue
  q=json.load(gzip.open(W/f'{label}-{n0}-ledger.json.gz'));a=q['witnesses']
  if not a:continue
  b=(R/'reference'/rec['files']['weights']['name']).read_bytes();assert H(b)==rec['files']['weights']['sha'];w0=np.frombuffer(b,'<f4');f=np.array([a['childVertices']for a in a],int);gg=np.array([a['stockVertices']for a in a],int)
  sf=((w0[gg]==0)|(w0[gg]==1)).sum(1);lf=(free[f]<1e-11).sum(1);gr=group[g.F[[a['parent']for a in a],0]]
  for c in [-1,*sorted(set(gr))]:
   s=np.ones(len(gr),bool)if c<0 else gr==c
   rows.append({'mode':m,'muscle':n0,'sourceGroup':int(c),'parentWitnesses':int(s.sum()),'latNearLockedVerticesByChild':np.bincount(lf[s],minlength=4).tolist(),'stockEndpointProxyVerticesByFace':np.bincount(sf[s],minlength=4).tolist(),'bothAllConstrained':int((s&(lf==3)&(sf==3)).sum()),'stockAllEndpointProxyLatHasFree':int((s&(lf<3)&(sf==3)).sum()),'latAllLockedStockHasNonendpoint':int((s&(lf==3)&(sf<3)).sum()),'minLatFreeSquaredMaxPerChild':float(np.max(free[f[s]],axis=1).min()),'medianLatFreeSquaredMaxPerChild':float(np.median(np.max(free[f[s]],axis=1)))})
out={'scope':__doc__,'rows':rows,'releaseReady':False};(W/'contact-freedom1230.json').write_text(json.dumps(out,indent=2))
for x in rows:
 if x['sourceGroup']<0:print(x,flush=True)
