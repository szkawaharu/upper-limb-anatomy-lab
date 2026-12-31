"""Refine high135 upper trap ambient chart using the exact known
source-separated contact parent witnesses from levator, rhomboid minor
and middle trapezius. Fixed stock neighbors during this trial; preserve
all source owner anchors and bone no-new point guard. Exact new contacts
independent after step, SAT overlap proxy not clearance."""
from pathlib import Path
s=Path('research/20261231-1400/trap-bone-tangent1400.py').read_text()
assert "initial=metrics(Y)" in s
s=s.replace("tag=seed+'-boneguard'","tag=seed+'-neighbor'")
k=s.index('def metrics(Y,grad=False):')
extra="""
class Neighbor:
 def __init__(self,k):
  O=D/(seed+'-part');q=json.load(open(O/'receipt.json'));Xsp=np.fromfile(O/'trap-source-mm.bin','<f8').reshape(-1,3);Fsp=np.fromfile(O/'trap-faces.bin','<u4').reshape(-1,3);parents=np.fromfile(O/'trap-parents.bin','<u4');assert H(Xsp.tobytes())==q['sourceMmSHA']and H(Fsp.tobytes())==q['facesSHA']and H(parents.tobytes())==q['parentSHA'];r=json.load(gzip.open(D/(seed+'-'+k+'-ledger.json.gz')));assert r['unresolved']==0 and r['positionASHA']==q['decodedSHA'];pairs=np.fromfile(D/(seed+'-'+k+'-pairs.u32'),'<u4').reshape(-1,2);key=lambda a,b:(a.astype(np.uint64)<<np.uint64(32))|b.astype(np.uint64);K=np.array([(a['parentA']<<32)|a['parentB']for a in r['witnesses']],np.uint64);pairs=pairs[np.isin(key(parents[pairs[:,0]],pairs[:,1]),K)];assert len(pairs)>0
  root=Path('/tmp/stock-component1000');sr=json.load(open(root/'receipt.json'));p=next(x for x in sr['poses']if x['angle']==135);rec=next(x for x in sr['source']if x['id']==k);f=(root/'reference'/rec['files']['faces']['name']).read_bytes();v=(root/p['files'][k]['name']).read_bytes();assert H(f)==rec['files']['faces']['sha']and H(v)==p['files'][k]['sha'];B=np.frombuffer(v,'<f4').reshape(-1,3).astype(float)/S;FB=np.frombuffer(f,'<u4').reshape(-1,3)
  V,inv=np.unique(Fsp[pairs[:,0]].ravel(),return_inverse=True);self.ix=inv.reshape(-1,3);self.j,self.w=g.weights(Xsp[V],lo,n,h);self.B=B[FB[pairs[:,1]]];self.k=k;self.parents=len(K);self.weight=1000./len(self.ix)
 def metric(self,Y,grad=False):
  P=np.einsum('ij,ijk->ik',self.w,Y[self.j]);a=P[self.ix];b=self.B;ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1])
  ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);n=np.linalg.norm(ax,axis=2);valid=n>1e-13;ax/=np.maximum(n[:,:,None],1e-13)
  ap=np.einsum('nvc,nkc->nvk',a,ax);bp=np.einsum('nvc,nkc->nvk',b,ax);v=np.where(np.c_[valid,valid],np.c_[ap.max(1)-bp.min(1),bp.max(1)-ap.min(1)],np.inf);r=np.arange(len(a));i=v.argmin(1);d=v[r,i];K=ax.shape[1];dep=np.maximum(d+.15,0);loss=float(self.weight*dep@dep);q={'neighbor':self.k,'witnessParentPairs':self.parents,'witnessChildPairs':len(d),'proxyOverlap':int((d>0).sum()),'proxyMarginViolation':int((dep>0).sum()),'proxyLoss':loss}
  if not grad:return q
  direction=ax[r,i%K]*np.where(i<K,1.,-1.)[:,None];j=np.where(i<K,np.argmax(ap[r,:,i%K],axis=1),np.argmin(ap[r,:,i%K],axis=1));ix=self.ix[r,j];G=np.zeros_like(P);np.add.at(G,ix,2*self.weight*dep[:,None]*direction);return q,scatter(self.j,self.w,G)
neighbors=[Neighbor(k)for k in ['v58Levator','v58RhomboidMinor','v59TrapMiddle']]
"""
s=s[:k]+extra+s[k:]
s=s.replace("loss=12*sum(x['loss']for x in rows)+.6*fl","contacts=[]\n for neigh in neighbors:\n  if grad:r0,G=neigh.metric(Y,True);GG+=2.5*G\n  else:r0=neigh.metric(Y)\n  contacts.append(r0)\n contactLoss=sum(r0['proxyLoss']for r0 in contacts)\n loss=12*sum(x['loss']for x in rows)+.6*fl+30*contactLoss")
s=s.replace("'fitRMSMm':float(np.sqrt(fl/1000)),'loss':loss","'fitRMSMm':float(np.sqrt(fl/1000)),'contactProxy':contacts,'contactProxyLoss':contactLoss,'loss':loss")
s=s.replace("and v['boneSeverity']<=q['boneSeverity']+1e-7:","and v['boneSeverity']<=q['boneSeverity']+1e-7 and v['contactProxyLoss']<q['contactProxyLoss']:")
s=s.replace("round(v['fitRMSMm'],3),'trust'","round(v['fitRMSMm'],3),'contact',round(v['contactProxyLoss'],3),'trust'")
s=s.replace("time.time()-ts>350","time.time()-ts>300")
exec(compile(s,'trap-neighbor-tangent','exec'))
