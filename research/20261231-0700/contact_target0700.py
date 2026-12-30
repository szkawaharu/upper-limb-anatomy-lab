"""Stock-near deltoid surface trial: conservative satellite contact planes,
exact binary32 candidate pair checks, hard bone and shape screens.
Only research at measured 135 degrees, not a material-volume model."""
from pathlib import Path
from fractions import Fraction as Fr
import subprocess
class ContactGuard:
 def __init__(self,Q,F,ix,S,D,O,mode='integrated',targetTag=None,priorExtra=None):
  import numpy as np,json,hashlib
  from scipy.sparse import csr_matrix
  self.np=np;self.Q=Q;self.reference=Q;self.F=F;self.ix=ix;self.S=S;self.D=D;self.O=O;self.n=3*int((ix>=0).sum());self.mid='v60DeltMid';self.rows=[];self.cuts={};self.lock=set();self.events=[]
  R=Path('/tmp/stock-trap-high0330');self.R=R
  base=json.load(open('work0600/results/exact-stock-135-integrated/receipt.json'))
  explore=json.load(open('work0600/results/exact-delt-direct-exploratory-direct-0-3-135-integrated/receipt.json' if targetTag is None else f'work0700/results/exact-{targetTag}-135-integrated/receipt.json'))
  m=json.load(open('work0500/render-payload/moving-manifest0500.json'))
  keys=[x['id']for x in json.load(open(R/'receipt.json'))['source']]
  self.mesh={}
  for k in keys:
   G=R/'reference'/f'{k}-faces.bin';V=R/f'{k}-135.f32'
   q=next((q for q in m['rows']if q['kind']==k and q['angle']==135 and 'moving' in q['modes']),None)
   if mode=='integrated' and q:
    V=Path('work0500/render-payload')/q['file'];assert hashlib.sha256(V.read_bytes()).hexdigest()==q['positionSHA']
    if k=='v59TrapUpper':G=D/'payload/trap-faces.u32'
   f=np.fromfile(G,'<u4').reshape(-1,3);v=np.fromfile(V,'<f4').reshape(-1,3)
   self.mesh[k]=(G,V,f,v.astype(float)/S,v)
  self.base={row['pair'][1]:{(i,j):ty for i,j,st,ty in row['actualHits']}for row in base['rows']}
  code=(D/'repo/research/pec_three_exact_contact1230.py').read_text()
  ns={'Q':Fr}; exec(compile(code[code.index('def add('):code.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'exact','exec'),ns);self.cl=ns['classifyQ']
  self.base_rank={'point':0,'segment':1,'area':2}
  for row in explore['rows']:
   k=row['pair'][1]
   for i,j,st,ty in row['actualHits']:
    if (i,j) not in self.base[k]:self.addcut(k,i,j)
  print('CONTACT_INITIAL',len(self.cuts),'locked',len(self.lock),flush=True)
 def addcut(self,k,i,j):
  np=self.np;key=(k,int(i),int(j))
  if key in self.cuts:return
  fa=self.F[i];fb=self.mesh[k][2][j];A=self.reference[fa];B=(self.reference if k==self.mid else self.mesh[k][3])[fb]
  ea=np.roll(A,-1,axis=0)-A;eb=np.roll(B,-1,axis=0)-B;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1])
  axes=np.vstack([na,nb,np.cross(ea[:,None,:],eb[None,:,:]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb),np.eye(3)])
  z=np.linalg.norm(axes,axis=1);axes=axes[z>1e-14]/z[z>1e-14,None]
  pa=A@axes.T;pb=B@axes.T;gap=pb.min(0)-pa.max(0);rev=pa.min(0)-pb.max(0)
  t=int(np.argmax(np.r_[gap,rev]));g=float(np.r_[gap,rev][t])
  if g<=1e-10:
   # Cannot certify a useful linear plane for this baseline witness.
   self.lock.update(int(v)for v in fa if self.ix[v]>=0)
   if k==self.mid:self.lock.update(int(v)for v in fb if self.ix[v]>=0)
   return
  direction=axes[t%len(axes)]*(1 if t<len(axes) else -1)
  self.cuts[key]=(direction,fa,fb,g)
 def reanchor(self,V):
  # Rebuild separating directions at the last independently exact-safe pose.
  # This changes a conservative optimization constraint, not actual contact
  # acceptance. Previously separated source pair identities stay guarded.
  keys=list(self.cuts);self.reference=V;self.cuts={}
  for k,i,j in keys:self.addcut(k,i,j)
  return len(self.cuts)
 def matrix(self,V):
  np=self.np
  from scipy.sparse import csr_matrix
  rr=[];cc=[];vv=[];rhs=[];idx=0
  for (k,i,j),(w,fa,fb,gap) in self.cuts.items():
   B=V if k==self.mid else self.mesh[k][3]
   # Every projected A vertex must remain below every B vertex;
   # preserve a fraction of baseline positive gap including float32 margin.
   reserve=min(gap*.50, max(gap*.10, .00012))
   for u in fa:
    for v in fb:
     if self.ix[u]<0 and (k!=self.mid or self.ix[v]<0):continue
     if self.ix[u]>=0:
      for l in range(3):rr.append(idx);cc.append(3*self.ix[u]+l);vv.append(w[l])
     if k==self.mid and self.ix[v]>=0:
      for l in range(3):rr.append(idx);cc.append(3*self.ix[v]+l);vv.append(-w[l])
     rhs.append(float((B[v]-V[u])@w-reserve));idx+=1
  return csr_matrix((vv,(rr,cc)),shape=(idx,self.n)),np.array(rhs)
 def check(self,Y):
  np=self.np;f32=(Y*self.S).astype('<f4');path=self.O/'contact-check.f32';f32.tofile(path)
  # Exact dyadic classifier for affected broad candidates not already at same
  # or greater baseline contact dimension. Full final independent audit follows.
  changed=np.any(Y!=self.Q,axis=1);af=changed[self.F].any(1);bad=[];unresolved=[]
  Araw=[tuple(Fr.from_float(float(t)) for t in z)for z in f32]
  for k,(G,V,F,Bmm,Braw) in self.mesh.items():
   out=self.O/'contact-check.u32';args=[str(self.D/'strict-broad0330'),str(path),str(self.mesh[self.mid][0])]
   if k==self.mid:args+=['self',str(out)]
   else:args += [str(V),str(G),str(out)]
   broad=subprocess.check_output(args,text=True);pairs=np.fromfile(out,'<u4').reshape(-1,2)
   if not len(pairs):continue
   p=pairs[af[pairs[:,0]]|(af[pairs[:,1]] if k==self.mid else False)]
   if not len(p):continue
   cache={}
   def get(v):
    v=int(v)
    if k==self.mid:return Araw[v]
    if v not in cache:cache[v]=tuple(Fr.from_float(float(t)) for t in Braw[v])
    return cache[v]
   for i,j in p:
    i,j=int(i),int(j);old=self.base[k].get((i,j))
    if old=='area':continue
    ty,_=self.cl([Araw[v]for v in self.F[i]],[get(v)for v in F[j]])
    if ty=='separated':continue
    if ty=='degenerate':unresolved.append((k,i,j,ty));continue
    if old is None or self.base_rank[ty]>self.base_rank[old]:bad.append((k,i,j,ty,old))
  return bad,unresolved
 def refine(self,bad,unresolved):
  for k,i,j,ty,old in bad:
   if old is None:self.addcut(k,i,j)
   else:
    self.lock.update(int(v)for v in self.F[i] if self.ix[v]>=0)
    if k==self.mid:self.lock.update(int(v)for v in self.F[j] if self.ix[v]>=0)
  for k,i,j,ty in unresolved:
   self.lock.update(int(v)for v in self.F[i] if self.ix[v]>=0)
   if k==self.mid:self.lock.update(int(v)for v in self.F[j] if self.ix[v]>=0)
