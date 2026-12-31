"""Common-map local constrained refinement from a fresh exact material and
global-monotonicity-certified mathematical initializer. Separate fixed and
guarded slide true owner rows, exact original geometry and ambient
injectivity guard. Numerical visual and bone objectives; full actual
contacts and rendering remain independent. Never an accepted geometry seed.
"""
from pathlib import Path
from types import SimpleNamespace
import numpy as np,sys,json,importlib.util,os,time,gzip
def load(n,p):
 s=importlib.util.spec_from_file_location(n,p);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
D=Path('research/20261231-1000');C=Path('research/20261231-1030');O=Path('../grid1200');B=Path('../grid1000');mat=load('mat',D/'component-material1000.py');p=mat.p;g=p.g;origgrp=g.grp.copy();g.grp=np.zeros_like(g.grp)
tm=load('tm',C/'tangent-step1030.py');vg=load('vg',C/'visible-guide-objective1030.py');sg=load('sg',C/'sliding-coupled-patch1030.py');bm=load('bm',C/'refresh-bone-planes1030.py')
mode,seedLabel,steps,w=sys.argv[1:];steps=int(steps);weight=float(w);t0=time.time();z=np.load(O/(seedLabel+'.npz'));h=float(z['step']);phase=tuple(json.load(open(O/(seedLabel+'.json')))['phase']);tag=f'commonrefine-{mode}-h{h:g}-p{"".join(map(str,phase))}-w{weight:g}';mt=json.load(open(O/(seedLabel+'-exact-material.json')));mo=json.load(open(O/(seedLabel+'-exact-monotone.json')));assert mt['allPassed'] and mo['allPassed'] and mt['fieldSHA']==mo['fieldSHA']==g.H(z['field'].tobytes())
lo,n,node,ix,pin,po,support,V,d,info=p.constraint(0,mode,h,phase,90);assert np.array_equal(lo,z['lo'])and np.array_equal(n,z['n']) and info['targetResidualMm']<5e-8
N=len(node);occ=z['retained'];boundary=z['boundary'];allia,allib=g.tetra_edges(n);active=np.tile(occ.ravel(),6);ia,ib=allia[active],allib[active];surf=np.tile(boundary.ravel(),6)[active];Rot=z['referenceRotation']
class Chart:
 def __init__(self,c=0):self.c=c;self.h=h;self.lo=lo;self.n=n;self.ix=ix;self.pin=pin;self.po=po;self.support=support;self.V=V;self.d=d;self.N=N;self.ia=ia;self.ib=ib;self.surf=surf;self.occ=occ;self.boundary=boundary
 def project(self,Y):
  r=Y.copy();r[self.support]+=self.V.T@(self.d-self.V@r[self.support]);return r
 def gradproject(self,G):
  r=G.copy();r[self.support]-=self.V.T@(self.V@r[self.support]);return r
 def scatter(self,j,w,gg):
  v=(w[:,:,None]*gg[:,None,:]).reshape(-1,3);return np.stack([np.bincount(j.ravel(),weights=v[:,k],minlength=self.N)for k in range(3)],1)
ch=Chart();m=SimpleNamespace(g=g,h=h,mode=mode,charts={0:ch},offset=np.array([0,N]),flatten=lambda Y:Y[0].ravel())
vis={c:vg.VisibleGuide(m,Chart(c)) for c in [0,7,8]}
gp=SimpleNamespace(**{k:getattr(g,k)for k in ['X','ids','owners','H','S','weights','transform','rigs']},grp=origgrp)
guards={}
if mode=='slide':
 os.environ['SLIDE_RESERVE_TIGHTEN']='.005'
 sub=[sg.Guard(SimpleNamespace(g=gp,h=h,mode=mode),c,ch,20 if c==7 else 40)for c in [7,8]]
 class GuardBoth:
  def __init__(self):
   self.pj=np.concatenate([x.pj for x in sub]);self.pw=np.concatenate([x.pw for x in sub]);self.target=np.concatenate([x.target for x in sub]);self.signedTarget=np.concatenate([x.signedTarget for x in sub]);self.fullDi=sub[0].fullDi
  def sliding(self,Y):
   rows=[x.sliding(Y)for x in sub];return tuple(np.concatenate([x[i]for x in rows])for i in range(4))
  def measure(self,Y):
   rows=[x.measure(Y)for x in sub];return {'patchGapCount':sum(x['patchGapCount']for x in rows),'signedDepthCount':sum(x['signedDepthCount']for x in rows),'maxPatchDistanceMm':max(x['maxPatchDistanceMm']for x in rows),'maxAddedDepthMm':max(x['maxAddedDepthMm']for x in rows),'severity':sum(x['severity']for x in rows),'rows':rows}
 guards[0]=GuardBoth()
# Original witness union + independent common-fixed source adverse ledger,
# no substitution of any prior rejected geometry.
pi=[];bn=[]
for f in [B/f'contact-planes90-{mode}.npz',B/f'extra-contact-planes1030-{mode}.npz',*Path('../grid1100').glob('contact-planes1100-*.npz'),Path('../grid1130/bone-ledger-points1130.npz')]:
 if f.exists():a=np.load(f);pi.extend(a['indices']);bn.extend(a['bone'])
for f in O.glob('common-fixed*-bone-ledger.json.gz'):
 for r in json.load(gzip.open(f)):pi.append(r['idx']);bn.append(r['bone'])
q=np.unique(np.rec.fromarrays([np.asarray(pi,int),np.asarray(bn)],names='idx,bone'));m.pi=q['idx'];m.planes={'bone':q['bone']};m.pn=np.zeros((len(q),3));m.pr=np.zeros(len(q));pj,pw=g.weights(g.X[m.pi],lo,n,h);m.maps={0:(np.empty(0,int),np.empty((0,4),int),np.empty((0,4)),np.arange(len(q)),pj,pw)}
bones=bm.DynamicBones(m)
def met(Y):
 K=g.J(Y,allia,allib,h);m0=mat.metrics(K[active],surf);B=Rot.T@K;v=np.linalg.eigvalsh(.5*(B+B.transpose(0,2,1)))[:,0];sl=guards[0].measure(Y)if guards else {'patchGapCount':0,'signedDepthCount':0};vg0={c:v0.measure(Y)for c,v0 in vis.items()};s=sum(a['squared']for a in vg0.values());n=sum(a['samples']for a in vg0.values());b0=bones.refresh({0:Y},False)
 return {**m0,'monoMin':float(v.min()),'monoBad':int((v<.012).sum()),'guard':sl,'guide':vg0,'guideRMSmm':float(np.sqrt(s/n)),'objective':weight*b0['actualWitnessDepthSeverity']+.2*s,**b0}
def good(q):return not(q['badTets']or q['monoBad']or q['guard']['patchGapCount']or q['guard']['signedDepthCount'])
def extra(Y,trust,inequality,off):
 K=g.J(Y[0],allia,allib,h);B=Rot.T@K;ev,E=np.linalg.eigh(.5*(B+B.transpose(0,2,1)));n0=0
 for i,j in zip(*np.where(ev<.04+6*trust/h)):
  e=E[i,:,j];grad=Rot@np.outer(e,e);gg=-grad.T/h;aa=3*allia[i,:,None]+np.arange(3);bb=3*allib[i,:,None]+np.arange(3)
  inequality(np.r_[aa.ravel(),bb.ravel()],np.r_[-gg.ravel(),gg.ravel()],float(ev[i,j]-.014));n0+=1
 return {'ambientMonoRows':n0}
m.extraInequalities=extra
s=(C/'tangent-step1030.py').read_text().replace(' A=coo_matrix((vu,(ru,cu))',' extra=m.extraInequalities(Y,trust,inequality,off)\n A=coo_matrix((vu,(ru,cu))').replace("meta={'success':bool(r.success)","meta={'monotoneGuard':extra,'success':bool(r.success)")
exec(compile(s,'monotone-local-lp','exec'),tm.__dict__)
Y=ch.project(z['field']);r=met(Y);assert good(r),{k:r[k]for k in ['badTets','monoBad','guard']};hist=[{'iteration':0,**r}];trust=.25
for it in range(1,steps+1):
 old=met(Y);bones.refresh({0:Y},True);pv=bones.points({0:Y});dep=np.maximum(m.pr-np.einsum('ij,ij->i',m.pn,pv),0);G=ch.scatter(pj,pw,-2*weight*dep[:,None]*m.pn)
 for c,v in vis.items():
  _,gg=v.objective(Y,.2);G+=h*h*gg
 G=ch.gradproject(G)
 delta,lp=tm.lp_direction(m,{0:Y},{0:G},guards,trust=trust,interior=.001)
 if delta is None:
  hist.append({'iteration':it,'LP':lp,'alpha':0,**old});trust*=.5
  if trust<.015:break
  continue
 alpha=1.;ok=False
 for _ in range(12):
  qy=ch.project(Y+alpha*delta.reshape(N,3));q=met(qy)
  if good(q)and q['objective']<old['objective']-1e-7:ok=True;break
  alpha*=.5
 if ok:Y=qy;trust=max(.025,min(.35,trust*max(.4,min(1.2,2*alpha))))
 else:q=old;alpha=0.;trust*=.5
 hist.append({'iteration':it,'LP':lp,'alpha':alpha,**q});print(tag,it,'alpha',alpha,'guide',round(q['guideRMSmm'],3),'bone',q['actualWitnessDepthDeficits'],'mono',round(q['monoMin'],4),'sec',round(time.time()-t0,1),flush=True)
 if trust<.015 or time.time()-t0>360:break
end=met(Y);assert good(end);dest=g.X[pin].copy()
for k in [1,2]:dest[po==k]=g.transform(g.X[pin[po==k]],k,g.rigs[90])
j,w=g.weights(g.X,lo,n,h);pos=(np.einsum('ij,ijk->ik',w,Y[j])*g.S).astype('<f4');assert np.array_equal(pos[pin],(dest*g.S).astype('<f4'))
f=O/(tag+'.npz');np.savez_compressed(f,lo=lo,n=n,step=h,field=Y,sourceIndices=ix,position=pos,retained=occ,boundary=boundary,referenceRotation=Rot)
out={'scope':__doc__,'mode':mode,'h':h,'phase':phase,'seedLabel':seedLabel,'sourceMathInitializerCertified':True,'guardedProximityPass':not(end['guard']['patchGapCount']or end['guard']['signedDepthCount']),'initial':hist[0],'final':end,'history':hist,'fieldSHA':g.H(Y.tobytes()),'fileSHA':g.H(f.read_bytes()),'positionSHA':g.H(pos.tobytes()),'seconds':time.time()-t0,'releaseReady':False};(O/(tag+'.json')).write_text(json.dumps(out,indent=2));print(tag,'DONE',out['seconds'],flush=True)
