"""Research-only exact-source parent contact guard extension.
For each dynamic LP trial, conservative expanded-BVH near pairs and
fixed separating-axis inequalities on candidate vertices prevent
potential new mixed contacts outside already adverse parent pairs.
Always use independent exact post-audit; numerical guard is not proof."""
from pathlib import Path
p=Path('research/20261231-1600/middle-h4-mixed1600.py').read_text()
# Insert new code inside its final embedded source before extra() is used.
guard=r'''
s=s.replace("tag=seed+'-mixed1600'","tag=seed+'-near1600'")
j0=s.index('def extra(YY,trust,inequality,off):')
near=r"""
class NearGuard:
 def __init__(self):
  self.O=D/(seed+'-parts');P=D/(seed+'-part');r=json.load(open(P/'receipt.json'));Xsp=np.fromfile(P/'middle-source-mm.bin','<f8').reshape(-1,3);self.F=np.fromfile(P/'middle-faces.bin','<u4').reshape(-1,3);self.pa=np.fromfile(P/'middle-parents.bin','<u4');assert H(Xsp.tobytes())==r['sourceMmSHA']and H(self.F.tobytes())==r['facesSHA']and H(self.pa.tobytes())==r['parentSHA'];self.j,self.w=g.weights(Xsp,lo,n,h);self.af=P/'middle-faces.bin';import os;self.out=D/(tag+'-near-dynamic-'+str(os.getpid())+'.f64');self.pairs=D/(tag+'-near-dynamic-'+str(os.getpid())+'.u32');self.neighbors=[]
  root=Path('/tmp/stock-component1000');sr=json.load(open(root/'receipt.json'));pr=next(x for x in sr['poses']if x['angle']==105)
  for rec in sr['source']:
   k=rec['id']
   if k=='v59TrapMiddle':continue
   led=json.load(gzip.open(self.O/('v59TrapMiddle--'+k+'-ledger.json.gz')));assert led['unresolved']==0 and led['positionASHA']==r['decodedSHA']and led['faceASHA']==r['facesSHA']
   K=np.array([(x['parentA']<<32)|x['parentB']for x in led['witnesses']],np.uint64)
   if k=='v59TrapUpper':
    bp=self.O/'v59TrapUpper-decoded.bin';bf=self.O/'v59TrapUpper-faces.bin';pb=np.fromfile(self.O/'v59TrapUpper-parents.bin','<u4');dtype='<f8';arg='f64:'+str(bp)
   else:
    bp=root/pr['files'][k]['name'];bf=root/'reference'/rec['files']['faces']['name'];pb=np.arange(bf.stat().st_size//12,dtype=np.uint32);dtype='<f4';arg=str(bp)
   v=bp.read_bytes();f=bf.read_bytes();assert H(v)==led['positionBSHA']and H(f)==led['faceBSHA'];Bv=np.frombuffer(v,dtype).reshape(-1,3).astype(float)/S;FB=np.frombuffer(f,'<u4').reshape(-1,3);self.neighbors.append((k,arg,str(bf),Bv,FB,pb,K))
 def constraints(self,U,trust,inequality):
  import subprocess
  P=np.einsum('ij,ijk->ik',self.w,U[self.j]);(P*S).astype('<f8').tofile(self.out);active=np.zeros(len(U),bool);active[np.asarray(m.localCols)//3]=True;vf=(active[self.j]&(self.w>1e-14)).any(1);af=vf[self.F].any(1)
  counts=[]
  for k,arg,bf,Bv,FB,pb,K in self.neighbors:
   # includes every possible close pair within per-axis trust plus
   # roundoff reserve. Near-pair output is a conservative superset.
   out=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(self.out),str(self.af),arg,bf,str(self.pairs),str(trust*S+1e-10)],text=True));pairs=np.fromfile(self.pairs,'<u4').reshape(-1,2);assert len(pairs)==out['exactCandidates'];total=len(pairs)
   key=(self.pa[pairs[:,0]].astype(np.uint64)<<np.uint64(32))|pb[pairs[:,1]].astype(np.uint64);pairs=pairs[af[pairs[:,0]]&~np.isin(key,K)]
   if not len(pairs):counts.append({'neighbor':k,'nearPairs':total,'guardPairs':0,'rows':0,'noPositiveAxis':0});continue
   a=P[self.F[pairs[:,0]]];b=Bv[FB[pairs[:,1]]];ea=a[:,[1,2,0]]-a;eb=b[:,[1,2,0]]-b;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);axes=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1);nn=np.linalg.norm(axes,axis=2);valid=nn>1e-13;axes/=np.maximum(nn[:,:,None],1e-13)
   ap=np.einsum('nvc,nkc->nvk',a,axes);bp=np.einsum('nvc,nkc->nvk',b,axes);gaps=np.where(np.c_[valid,valid],np.c_[bp.min(1)-ap.max(1),ap.min(1)-bp.max(1)],-np.inf);r=np.arange(len(a));ix=gaps.argmax(1);gap=gaps[r,ix];K0=axes.shape[1];direc=axes[r,ix%K0]*np.where(ix<K0,1.,-1.)[:,None];lower=np.einsum('nvc,nc->nv',b,direc).min(1)
   sel=np.flatnonzero(gap>1e-8);nr=0
   for i in sel:
    for v in self.F[pairs[i,0]]:
     if not vf[v]:continue
     slack=float(lower[i]-P[v]@direc[i]);assert slack>0
     if slack>np.sqrt(3)*trust+.02:continue
     cols=3*self.j[v,:,None]+np.arange(3);coeff=self.w[v,:,None]*direc[i]
     inequality(cols.ravel(),coeff.ravel(),slack-min(1e-5,.5*slack));nr+=1
   counts.append({'neighbor':k,'nearPairs':total,'guardPairs':int(len(sel)),'rows':nr,'noPositiveAxis':int(len(pairs)-len(sel))})
  return counts
nearGuard=NearGuard()
"""
s=s[:j0]+near+s[j0:]
s=s.replace("return {'monoRows':nmono,'bonePointGuardRows':npoint}","return {'monoRows':nmono,'bonePointGuardRows':npoint,'nearMixed':nearGuard.constraints(YY[0],trust,inequality)}")
s=s.replace("time.time()-ts>540","time.time()-ts>300")
# Keep trial count small and current parent geometry fixed for final proof.
'''
# Insert into the embedded extra immediately before final compile.
needle="exec(compile(s,'middle-h4-mixed-source','exec'))"
assert needle in p
HOOK=guard+needle
p=p.replace(needle,'exec(HOOK)')
exec(compile(p,'middle-near-guard-wrapper','exec'))
