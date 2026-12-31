"""Generate sparse separating-plane cuts from observed new original parent
contacts of a diagnostic proposal. The actual accepted prior source
shape is the reference; failed proposal is not adopted or a starting
field. Constrain only witnessed child pairs and re-run from checked seed.
All exact source-relative mixed contact gates remain independently required.
"""
def witnessedCuts(U,trust,capture,candidates):
 import gzip
 P=np.einsum('ij,ijk->ik',nearGuard.w,U[nearGuard.j]);rows=[]
 for k,arg,bf,Bv,FB,pb,K in nearGuard.neighbors:
  fA=nearGuard.F;allPairs=[]
  old=json.load(gzip.open(nearGuard.O/('v60DeltPost--'+k+'-ledger.json.gz')));prev={(w['parentA'],w['parentB'])for w in old['witnesses']}
  for tag0 in candidates:
   O=D/(tag0+'-parts');path=O/('v60DeltPost--'+k+'-ledger.json.gz')
   if not path.exists():continue
   r=json.load(gzip.open(path));assert r['unresolved']==0 and r['faceASHA']==old['faceASHA'] and r['faceBSHA']==old['faceBSHA'] and r['positionBSHA']==old['positionBSHA']
   new={(w['parentA'],w['parentB'])for w in r['witnesses']}-prev
   if not new:continue
   p=np.fromfile(O/('v60DeltPost--'+k+'-pairs.u32'),'<u4').reshape(-1,2)
   key=(nearGuard.pa[p[:,0]].astype(np.uint64)<<np.uint64(32))|pb[p[:,1]].astype(np.uint64);newKey=np.array([(a<<32)|b for a,b in new],np.uint64);p=p[np.isin(key,newKey)];allPairs.append(p)
  if not allPairs:continue
  pairs=np.unique(np.concatenate(allPairs),axis=0)
  a=P[fA[pairs[:,0]]];b=Bv[FB[pairs[:,1]]];ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);axes=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1)
  norm=np.linalg.norm(axes,axis=2);valid=norm>1e-13;axes/=np.maximum(norm[:,:,None],1e-13);ap=np.einsum('nvc,nkc->nvk',a,axes);bp=np.einsum('nvc,nkc->nvk',b,axes);gaps=np.where(np.c_[valid,valid],np.c_[bp.min(1)-ap.max(1),ap.min(1)-bp.max(1)],-np.inf);r=np.arange(len(a));ix=gaps.argmax(1);gap=gaps[r,ix];K0=axes.shape[1];direc=axes[r,ix%K0]*np.where(ix<K0,1.,-1.)[:,None];lower=np.einsum('nvc,nc->nv',b,direc).min(1)
  nr=0;skipped=[]
  for i in range(len(pairs)):
   if gap[i]<=1e-9:skipped.append(tuple(map(int,pairs[i])));continue
   for v in fA[pairs[i,0]]:
    slack=float(lower[i]-P[v]@direc[i]);assert slack>0
    if slack>np.sqrt(3)*trust+.02:continue
    cols=3*nearGuard.j[v,:,None]+np.arange(3);coeff=nearGuard.w[v,:,None]*direc[i]
    capture(cols.ravel(),coeff.ravel(),slack-min(1e-5,.5*slack));nr+=1
  rows.append(dict(neighbor=k,diagnosticPairs=len(pairs),positiveSeparation=int((gap>1e-9).sum()),rows=nr,skippedNoNumericalAxis=skipped,minimumPositiveGap=float(gap[gap>1e-9].min(initial=np.inf))))
 return rows
