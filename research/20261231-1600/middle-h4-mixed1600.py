"""Research-only H4 middle trapezius mixed contact guard at 105°.
Preserve actual current inherited owner equations including solved local
nullspace; freeze all strong support node values during this step.
Use original-source exact separated-parent contact witnesses against
four neighbors, source bone-depth reserve and soft source rays. Limit
LP variables to largest gradients and incident tetrahedra. Exact
post-audit is separate, proxy loss is not proof of contact clearance."""
from pathlib import Path
import itertools,ast
p=Path('research/20261231-1530/middle-guard105-1530.py').read_text()
# Build the previous tested source-preserving bone + ray guard, then
# inject the additional mixed guard at the final source execution.
old="exec(compile(s,'middle-boneguard','exec'))"
# p contains a nested wrapper adding a rig lookup, and previous code
# has exactly one inner source execution. Preserve that lookup patch.
extra=r"""
s=s.replace("tag=seed+'-boneguard1530'","tag=seed+'-mixed1600'")
s=s.replace("time.time()-ts>240","time.time()-ts>540")
# Keep the existing proven H4 nullspace values unchanged in this step.
s=s.replace("pinScapula=z['pinScapula']","pinScapula=z['pinScapula'],nullspaceBasis=z['nullspaceBasis']")
s=s.replace("trust=.6","trust=.2")
k=s.index('def metrics(Y,grad=False):')
insert=r'''
class Neighbor:
 def __init__(self,k):
  O=D/(seed+'-parts');P=D/(seed+'-part');r0=json.load(open(P/'receipt.json'));Xsp=np.fromfile(P/'middle-source-mm.bin','<f8').reshape(-1,3);Fsp=np.fromfile(P/'middle-faces.bin','<u4').reshape(-1,3);parents=np.fromfile(P/'middle-parents.bin','<u4');assert H(Xsp.tobytes())==r0['sourceMmSHA']and H(Fsp.tobytes())==r0['facesSHA']and H(parents.tobytes())==r0['parentSHA']
  r=json.load(gzip.open(O/('v59TrapMiddle--'+k+'-ledger.json.gz')));assert r['unresolved']==0 and r['positionASHA']==r0['decodedSHA'] and r['faceASHA']==r0['facesSHA']
  pairs=np.fromfile(O/('v59TrapMiddle--'+k+'-pairs.u32'),'<u4').reshape(-1,2);key=lambda a,b:(a.astype(np.uint64)<<np.uint64(32))|b.astype(np.uint64);K=np.array([(x['parentA']<<32)|x['parentB']for x in r['witnesses']],np.uint64)
  if k=='v59TrapUpper':
   v=(O/'v59TrapUpper-decoded.bin').read_bytes();f=(O/'v59TrapUpper-faces.bin').read_bytes();pb=np.fromfile(O/'v59TrapUpper-parents.bin','<u4');dtype='<f8'
  else:
   root=Path('/tmp/stock-component1000');sr=json.load(open(root/'receipt.json'));pr=next(x for x in sr['poses']if x['angle']==105);rec=next(x for x in sr['source']if x['id']==k);f=(root/'reference'/rec['files']['faces']['name']).read_bytes();v=(root/pr['files'][k]['name']).read_bytes();pb=np.arange(len(f)//12,dtype=np.uint32);dtype='<f4'
  assert H(f)==r['faceBSHA'] and H(v)==r['positionBSHA'];pairs=pairs[np.isin(key(parents[pairs[:,0]],pb[pairs[:,1]]),K)];assert len(pairs)>0
  Bv=np.frombuffer(v,dtype).reshape(-1,3).astype(float)/S;FB=np.frombuffer(f,'<u4').reshape(-1,3);V,inv=np.unique(Fsp[pairs[:,0]].ravel(),return_inverse=True);self.ix=inv.reshape(-1,3);self.j,self.w=g.weights(Xsp[V],lo,n,h);self.B=Bv[FB[pairs[:,1]]];self.k=k;self.parents=len(K);self.weight=1000./len(self.ix)
 def metric(self,Y,grad=False):
  P=np.einsum('ij,ijk->ik',self.w,Y[self.j]);a=P[self.ix];b=self.B;ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1])
  ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);n=np.linalg.norm(ax,axis=2);valid=n>1e-13;ax/=np.maximum(n[:,:,None],1e-13)
  ap=np.einsum('nvc,nkc->nvk',a,ax);bp=np.einsum('nvc,nkc->nvk',b,ax);v=np.where(np.c_[valid,valid],np.c_[ap.max(1)-bp.min(1),bp.max(1)-ap.min(1)],np.inf);r=np.arange(len(a));i=v.argmin(1);d=v[r,i];K=ax.shape[1];dep=np.maximum(d+.15,0);loss=float(self.weight*dep@dep);q={'neighbor':self.k,'witnessParentPairs':self.parents,'witnessChildPairs':len(d),'proxyOverlap':int((d>0).sum()),'proxyMarginViolation':int((dep>0).sum()),'proxyLoss':loss}
  if not grad:return q
  direction=ax[r,i%K]*np.where(i<K,1.,-1.)[:,None];j=np.where(i<K,np.argmax(ap[r,:,i%K],axis=1),np.argmin(ap[r,:,i%K],axis=1));ix=self.ix[r,j];G=np.zeros_like(P);np.add.at(G,ix,2*self.weight*dep[:,None]*direction);return q,scatter(self.j,self.w,G)
neighbors=[Neighbor(k)for k in ['v58RhomboidMajor','v58Levator','v59TrapUpper','v59TrapLower']]
print('mixed witnesses',[(x.k,x.parents,len(x.ix))for x in neighbors],flush=True)
'''
s=s[:k]+insert+s[k:]
s=s.replace("loss=12*sum(x['loss']for x in rows)+.6*fl+.5*rRay['loss']","contacts=[]\n for neigh in neighbors:\n  if grad:r0,G=neigh.metric(Y,True);GG+=2.5*G\n  else:r0=neigh.metric(Y)\n  contacts.append(r0)\n contactLoss=sum(r0['proxyLoss']for r0 in contacts)\n loss=12*sum(x['loss']for x in rows)+.6*fl+.5*rRay['loss']+30*contactLoss")
s=s.replace("'rayFit':rRay,'loss':loss","'rayFit':rRay,'contactProxy':contacts,'contactProxyLoss':contactLoss,'loss':loss")
s=s.replace("and v['rayFit']['loss']<=q['rayFit']['loss']+1e-7:","and v['rayFit']['loss']<=q['rayFit']['loss']+1e-7 and v['contactProxyLoss']<q['contactProxyLoss']-1e-8:")
s=s.replace("'ray',round(v['rayFit']['rmsMm'],3),'trust'","'ray',round(v['rayFit']['rmsMm'],3),'mixed',round(v['contactProxyLoss'],3),'trust'")
# Replace LP execution with global-to-local variable mapping; all
# nonlinear tests still use the full lattice.
needle="exec(compile(s,'trap-bone-guard-tangent','exec'),tm.__dict__)"
local=r'''
s=s.replace("N=3*int(m.offset[-1]);ru=[]","Nfull=3*int(m.offset[-1]);fullCols=np.asarray(m.localCols);mp=np.full(Nfull,-1,int);mp[fullCols]=np.arange(len(fullCols));N=len(fullCols);ru=[]")
s=s.replace("cols=np.asarray(cols,int).ravel();vals=np.asarray(vals,float).ravel();ok=np.abs(vals)>1e-15","cols=mp[np.asarray(cols,int).ravel()];vals=np.asarray(vals,float).ravel();ok=(np.abs(vals)>1e-15)&(cols>=0)\n  if not np.any(ok):return")
s=s.replace("c=m.flatten(G);scale=", "c=m.flatten(G)[fullCols];scale=")
s=s.replace("return d,meta","d0=np.zeros(Nfull);d0[fullCols]=d;return d0,meta")
exec(compile(s,'middle-local-tangent','exec'),tm.__dict__)
loc=tm.lp_direction
def local_direction(m,Y,G,guards,trust=.25,interior=.002):
 ch=m.charts[0];ai,bi,ss=ch.ia,ch.ib,ch.surf;norm=np.linalg.norm(G[0],axis=1);norm[fixed]=0
 candidates=np.flatnonzero(norm>1e-12);pick=candidates[np.argsort(-norm[candidates],kind='stable')[:300]];mask=np.zeros(len(norm),bool);mask[pick]=True
 near=(mask[ai]|mask[bi]).any(1);# add neighbors to selected incident tets only
 nb=np.unique(np.r_[ai[near].ravel(),bi[near].ravel()]);nb=nb[~np.isin(nb,fixed)];mask[nb]=True
 active=(mask[ai]|mask[bi]).any(1);ch.ia=ai[active];ch.ib=bi[active];ch.surf=ss[active];m.localCols=(np.flatnonzero(mask)[:,None]*3+np.arange(3)).ravel()
 try:
  d,q=loc(m,Y,G,guards,trust,interior);q.update(activeNodes=int(mask.sum()),activeTets=int(active.sum()));return d,q
 finally:ch.ia=ai;ch.ib=bi;ch.surf=ss
tm.lp_direction=local_direction
'''
s=s.replace(needle,local)
exec(compile(s,'middle-h4-mixed-source','exec'))
"""
# The final executable nested source is passed through a global hook that
# receives s. This avoids editing any prior durable file.
# Rebuild the previous wrapper deterministically (its nested p string).
# Replace its exec with our extension only after p has been prepared.
# p is previous wrapper text; execute all lines before final outer exec.
outer=p.rsplit("exec(compile(p,'middle-guard105','exec'))",1)[0]
exec(compile(outer,'previous-middle-wrapper','exec'))
# p now is the processed previous middle-boneguard source. It ends with
# actual rig replacement + final s execution.
assert old in p
p=p.replace(old,extra)
exec(compile(p,'middle-mixed-wrapper','exec'))
