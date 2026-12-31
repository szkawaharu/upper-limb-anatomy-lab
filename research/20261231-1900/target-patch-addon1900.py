"""Construct coherent shallow exact-parent contact separation batches.
Use only existing source-separated pair ledgers, no new source owner.
A fixed separating axis is a sufficient linear local condition for
each selected child pair. Nonlinear exact global audit still required."""
class TargetPatch:
 def __init__(self,k,cell):
  self.k=k;self.cell=tuple(cell);P=D/(seed+'-part');O=D/(seed+'-parts');q=json.load(open(P/'receipt.json'));self.X=np.fromfile(P/'middle-source-mm.bin','<f8').reshape(-1,3);self.F=np.fromfile(P/'middle-faces.bin','<u4').reshape(-1,3);self.pa=np.fromfile(P/'middle-parents.bin','<u4')
  self.j,self.w=g.weights(self.X,lo,n,h);self.P=np.einsum('ij,ijk->ik',self.w,Y[self.j]);free=(self.w*~np.isin(self.j,fixed)).sum(1)
  led=json.load(gzip.open(O/('v59TrapMiddle--'+k+'-ledger.json.gz')));assert led['unresolved']==0 and led['positionASHA']==q['decodedSHA'];keys=np.array([(x['parentA']<<32)|x['parentB']for x in led['witnesses']],np.uint64);pairs=np.fromfile(O/('v59TrapMiddle--'+k+'-pairs.u32'),'<u4').reshape(-1,2)
  if k=='v59TrapUpper':
   bp=O/'v59TrapUpper-decoded.bin';bf=O/'v59TrapUpper-faces.bin';pb=np.fromfile(O/'v59TrapUpper-parents.bin','<u4');dtype='<f8'
  else:
   rec=next(x for x in sr['source']if x['id']==k);bp=R/p0['files'][k]['name'];bf=R/'reference'/rec['files']['faces']['name'];pb=np.arange(bf.stat().st_size//12,dtype=np.uint32);dtype='<f4'
  assert H(bp.read_bytes())==led['positionBSHA']and H(bf.read_bytes())==led['faceBSHA']
  V=np.fromfile(bp,dtype).reshape(-1,3).astype(float)/S;FB=np.fromfile(bf,'<u4').reshape(-1,3);key=(self.pa[pairs[:,0]].astype(np.uint64)<<np.uint64(32))|pb[pairs[:,1]].astype(np.uint64);ok=np.isin(key,keys);pairs=pairs[ok];key=key[ok]
  a=self.P[self.F[pairs[:,0]]];b=V[FB[pairs[:,1]]];ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);nn=np.linalg.norm(ax,axis=2);valid=nn>1e-13;ax/=np.maximum(nn[:,:,None],1e-13)
  ax=np.concatenate([ax,-ax],axis=1);valid=np.concatenate([valid,valid],axis=1);ap=np.einsum('nvc,nkc->nvk',a,ax);bp=np.einsum('nvc,nkc->nvk',b,ax);depth=np.where(valid,ap.max(1)-bp.min(1),np.inf);r=np.arange(len(a));i=depth.argmin(1);d=depth[r,i]
  representatives=[]
  for kk in np.unique(key):
   ix=np.flatnonzero(key==kk);j=ix[np.argmax(d[ix])];src=self.X[self.F[pairs[j,0]]].mean(0);vcell=tuple(np.floor((src-lo)/8).astype(int))
   if vcell!=self.cell or d[j]>.08 or np.min(free[self.F[pairs[ix,0]]])<.5:continue
   representatives.append((int(kk),ix,j,ax[j,i[j]],float(d[j])))
  assert representatives, (k,cell)
  # Coherent batch: candidate directions from each existing contact
  # representative. For each witness child choose the best axis within
  # 60 degrees of the common trial direction. Avoid contradictory shifts.
  best=None
  for kk,ix,j,direc,d0 in representatives:
   coh=np.einsum('nkd,d->nk',ax,direc)>=.50;dp=np.where(coh,depth,np.inf);choice=dp.argmin(1);d1=dp[r,choice]
   candidates=[]
   for k2,ix2,j2,dr,d2 in representatives:
    worse=float(np.max(d1[ix2]))
    if worse<=.085 and np.dot(dr,direc)>.38:candidates.append((k2,ix2,worse))
   score=len(candidates)
   if best is None or score>best[0]:best=(score,direc,choice,candidates,d1)
  assert best and best[0]>0;score,self.dir,choice,candidates,d1=best
  self.candidates=sorted(candidates,key=lambda x:(x[2],x[0]));self.key=key;self.pairs=pairs;self.ax=ax[r,choice];self.lower=np.einsum('nvc,nc->nv',b,self.ax).min(1);self.depth=d1;self.chosen=[]
  print('target cell',k,cell,'representatives',len(representatives),'coherent',score,'direction',self.dir.tolist(),flush=True)
 def select(self,n0):
  self.chosen=self.candidates[:n0];ix=np.unique(np.concatenate([x[1]for x in self.chosen]));v=np.unique(self.F[self.pairs[ix,0]].ravel());self.nodes=np.unique(self.j[v][self.w[v]>1.e-14]);self.nodes=np.setdiff1d(self.nodes,fixed);self.ix=ix
  print('target batch',len(self.chosen),'child pair constraints',len(ix),'free support nodes',len(self.nodes),flush=True)
 def rows(self,U,inequality):
  A=np.einsum('ij,ijk->ik',self.w,U[self.j]);n=0
  for i in self.ix:
   for v in self.F[self.pairs[i,0]]:
    d=self.ax[i];slack=float(self.lower[i]-A[v]@d)-.002
    cols=3*self.j[v,:,None]+np.arange(3);coef=self.w[v,:,None]*d;inequality(cols.ravel(),coef.ravel(),slack);n+=1
  return n
 def predicted(self,U):
  A=np.einsum('ij,ijk->ik',self.w,U[self.j]);ix=self.ix;delta=self.lower[ix]-np.einsum('nvc,nc->nv',A[self.F[self.pairs[ix,0]]],self.ax[ix]).max(1)
  cc={int(i):float(v)for i,v in zip(ix,delta)}
  return sum(all(cc[int(i)]>1.e-5 for i in z[1])for z in self.chosen)
