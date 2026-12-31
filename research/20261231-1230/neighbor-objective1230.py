"""Local separating-axis losses on exact source-separated mixed triangle
witnesses. Stock neighbor meshes are nonmanifold: no signed volume or
inside/outside assumption. A loss decrease is NOT an exact contact pass.
All actual child and stock pairs must be re-audited independently."""
from pathlib import Path
import numpy as np,json,gzip
class Neighbor:
 def __init__(self,g,ch,mode,margin=.25):
  self.g=g;self.ch=ch;self.margin=margin
  D=Path('../grid1200')/f'commonrefine-{mode}-h12-p000-w2.5-part';label=D.name.removesuffix('-part');p=Path('../grid1230')
  q=json.load(open(D/'receipt.json'));X=np.fromfile(D/f'{mode}-source-mm.bin','<f8').reshape(-1,3);assert g.H(X.tobytes())==q['sourceMmSHA']
  F=np.fromfile(D/f'{mode}-faces.bin','<u4').reshape(-1,3);assert g.H(F.tobytes())==q['facesSHA']
  stock=Path('/tmp/stock-component1000');sr=json.load(open(stock/'receipt.json'));pose=next(a for a in sr['poses']if a['angle']==90)
  self.rows=[];aa=[];bb=[];cw=[]
  files=sorted(p.glob(label+'-*-ledger.json.gz'));assert len(files)==16,len(files)
  for path in files:
   row=json.load(gzip.open(path));assert row['decodedSHA']==q['decodedSHA']and row['fSHA']==q['facesSHA'] and row['unresolved']==0
   ws=row['witnesses'];k=row['muscle'];rec=next(x for x in sr['source']if x['id']==k)
   if not ws:continue
   f=stock/'reference'/rec['files']['faces']['name'];v=stock/pose['files'][k]['name'];assert g.H(f.read_bytes())==row['stockFacesSHA']and g.H(v.read_bytes())==row['stockPoseSHA']
   yf=np.fromfile(v,'<f4').reshape(-1,3).astype(float)/g.S;gf=np.fromfile(f,'<u4').reshape(-1,3)
   A=np.array([r['childVertices']for r in ws],int);assert np.array_equal(A,F[[r['child']for r in ws]])
   B=gf[[r['stockFace']for r in ws]];assert np.array_equal(B,np.array([r['stockVertices']for r in ws],int))
   self.rows.append((k,len(aa) and len(np.concatenate(aa)) or 0,len(ws)))
   aa.append(A);bb.append(yf[B]);cw.append(np.full(len(ws),1000./len(ws)))
  A=np.concatenate(aa);self.B=np.concatenate(bb);self.weight=np.concatenate(cw)
  self.n=len(A);ids,j=np.unique(A.ravel(),return_inverse=True);self.child=j.reshape(-1,3)
  self.pj,self.pw=g.weights(X[ids],ch.lo,ch.n,ch.h)
  b=self.B;self.eb=b[:,[1,2,0]]-b;self.nb=np.cross(self.eb[:,0],self.eb[:,1])
 def score(self,Y,gradient=False):
  P=np.einsum('ij,ijk->ik',self.pw,Y[self.pj]);A=P[self.child];B=self.B;ea=A[:,[1,2,0]]-A;na=np.cross(ea[:,0],ea[:,1]);eb=self.eb;nb=self.nb
  ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1)
  n=np.linalg.norm(ax,axis=2);valid=n>1e-11;ax=ax/np.maximum(n[:,:,None],1e-11)
  ap=np.einsum('nvc,nkc->nvk',A,ax);bp=np.einsum('nvc,nkc->nvk',B,ax)
  g1=np.max(ap,axis=1)-np.min(bp,axis=1);g2=np.max(bp,axis=1)-np.min(ap,axis=1);gg=np.where(np.concatenate([valid,valid],1),np.concatenate([g1,g2],1),np.inf);ii=np.argmin(gg,axis=1);q=np.arange(len(ii));p=gg[q,ii];K=ax.shape[1];assert np.isfinite(p).all()
  depth=np.maximum(p+self.margin,0);score=float(np.dot(self.weight,depth**2));rows={k:{'witnesses':n,'positiveSATOverlap':int((p[i:i+n]>0).sum()),'marginViolations':int((depth[i:i+n]>0).sum()),'maxPushMm':float(p[i:i+n].max(initial=0)),'weightedLoss':float(np.dot(self.weight[i:i+n],depth[i:i+n]**2))}for k,i,n in self.rows}
  result={'neighborWitnessRows':len(p),'neighborProxyOverlaps':int((p>0).sum()),'neighborProxyLoss':score,'neighborMarginMm':self.margin,'neighborRows':rows}
  if not gradient:return result
  # Treat current best axis as fixed within the local gradient. Nonlinear
  # objective recomputed at each trial; no signed distance assumption.
  ni=ii%K;direction=ax[q,ni]*np.where(ii<K,1.,-1.)[:,None];choose=np.where(ii<K,np.argmax(ap[q,:,ni],axis=1),np.argmin(ap[q,:,ni],axis=1))
  gg=(2*self.weight*depth)[:,None]*direction;ix=self.child[q,choose];v=np.stack([np.bincount(ix,weights=gg[:,i],minlength=len(P))for i in range(3)],1)
  return result,self.ch.scatter(self.pj,self.pw,v)
