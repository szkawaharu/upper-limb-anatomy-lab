"""Fresh paired numerical optimizer for fixed LAT groups7+8, separate
charts with local source-derived cross separating-axis guard. Starts
from original neutral; all existing true owners, material and bone
proxy gates retained; no failed pose data used as an initial field.
Every selected original parent pair's exact-conforming cut vertices
are tested. The fixed-axis LP is feasible without material but this
coupled nonlinear problem may fail. No unselected cross/full-body/
continuous/physical-device qualification. Artificial stages are not poses."""
import numpy as np,json,gzip,hashlib,sys,os,time,importlib.util
from pathlib import Path
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
H=lambda b:hashlib.sha256(b).hexdigest();O=Path('../grid0700');R=Path('research/20270101-0730');start=time.time()
src=Path('research/20270101-0700/lat135-boneguard-reweight100-0700.py').read_text();src=src[:src.index('t=0.;prev=node.copy();step=stepStart;hist=[]')]
# Lift existing tested material, mono, bone and pin objective into a factory.
src=src.replace('def optimize(prev,t):','def prepare(prev,t):').replace(" if good(q)and(mode=='fixed'or q['releasedRMSmm']<.12):return seed,q,0\n",'')
src=src[:src.index(' best=seed;bestq=q;it=0')]+' return seed,d,obj\n'
Gs=[]
orig=sys.argv.copy()
for c,ref in [(7,'.5'),(8,'.6')]:
 sys.argv=[orig[0],'fixed','6','110','800','.12',ref,str(c)];os.environ['QA_BONE_GROUP']=str(c);os.environ['OPT_MARGIN']='.01';ns={'__name__':f'group{c}','__file__':str(R/'lat135-coupled-fixed0730.py')};exec(compile(src,f'original-group{c}-objective','exec'),ns);Gs.append(ns)
sys.argv=orig
g=Gs[0]['g'];L=json.load(gzip.open(R/'lat135-cross-separator-ledger0730.json.gz'));assert L['sourceSHA']==H(g.X0.tobytes());ledger=L['rows']['fixed']['separatorRows'];P=len(ledger)
owners=[0,1,2];s=np.isin(g.grp[g.ids],[7,8]);pp=g.ids[s];oo=g.owners[s];trees={k:cKDTree(g.X[pp[oo==k]])for k in owners};rv={0:np.zeros(3),1:Rotation.from_quat(g.rigs[135]['scapula']['q']).as_rotvec(),2:Rotation.from_quat(g.rigs[135]['humerus']['q']).as_rotvec()}
n0=np.array([r['unitAxis']for r in ledger]);marg=np.minimum(.02,.1*np.array([r['sourceGapMm']for r in ledger]));cent=np.array([g.X[g.F[np.array(r['parents'])]].mean((0,1)) for r in ledger]);dist=np.column_stack([trees[k].query(cent)[0] for k in owners]);w=1/(dist+1)**2;w/=w.sum(1)[:,None];V=w@np.array([rv[k]for k in owners])
tags=['component135-checkpoint-g7-fixed-h6-p110-r0.5-m0.01','component135-checkpoint-g8-fixed-h6-p110-r0.6-m0.01']
parts=[]
for ns,tag,side in zip(Gs,tags,range(2)):
 d=O/(tag+'-part');r=json.load(open(d/'receipt.json'))
 def rd(k,t,hh,m):
  b=(d/(k+'.bin')).read_bytes();assert H(b)==r[hh];return np.frombuffer(b,t).reshape(-1,m)
 X=rd('source-mm','<f8','sourceMmSHA',3);F=rd('faces','<u4','facesSHA',3);pa=rd('parents','<u4','globalParentsSHA',1).ravel();order=np.argsort(pa,kind='stable');uu,ff,cc=np.unique(pa[order],return_index=True,return_counts=True);wanted={r['parents'][side]for r in ledger};cache={}
 for k,i,j in zip(uu,ff,cc):
  if int(k) in wanted:
   ids=np.unique(F[order[i:i+j]]);cache[int(k)]=g.weights(X[ids],ns['lo'],ns['n'],ns['h'])
 assert set(cache)==wanted
 J=[];W=[];I=[];starts=[];n=0
 for k,r in enumerate(ledger):
  jj,ww=cache[r['parents'][side]];starts.append(n);J.append(jj);W.append(ww);I.append(np.full(len(jj),k,int));n+=len(jj)
 parts.append((np.concatenate(J),np.concatenate(W),np.concatenate(I),np.array(starts,int)))
def cross(Y,t,grad=False):
 normal=Rotation.from_rotvec(V*t).apply(n0);proj=[]
 for y,(j,w,i,ss)in zip(Y,parts):proj.append(np.einsum('ij,ij->i',np.einsum('ij,ijk->ik',w,y[j]),normal[i]))
 a,b=proj;ma=np.maximum.reduceat(a,parts[0][3]);mb=np.minimum.reduceat(b,parts[1][3]);gap=mb-ma;err=np.maximum(marg-gap,0);stats=dict(violations=int((err>1e-6).sum()),severity=float(err@err),minGapMm=float(gap.min()),maxShortfallMm=float(err.max(initial=0)),pairs=P)
 if not grad:return stats
 grads=[]
 for y,(j,w,i,ss),p,x,sg in zip(Y,parts,proj,[ma,mb],[1,-1]):
  # Equal gradient share for tied extreme vertices; valid subgradient.
  mask=np.abs(p-x[i])<1e-12;cnt=np.add.reduceat(mask.astype(int),ss);coeff=sg*2*err[i]*mask/np.maximum(cnt[i],1);gg=w[:,:,None]*coeff[:,None,None]*normal[i,None,:]
  grads.append(np.stack([np.bincount(j.ravel(),weights=gg[:,:,k].ravel(),minlength=len(y))for k in range(3)],1))
 return stats,grads
def metrics(Y,t):
 q=[ns['met'](y,t)for ns,y in zip(Gs,Y)];return dict(groups=q,cross=cross(Y,t))
def good(q):return all(ns['good'](x)for ns,x in zip(Gs,q['groups'])) and not q['cross']['violations']
def key(q):
 return (sum(x['negativeDetTets']for x in q['groups']),sum(x['sumViolationSquared']+x['monotoneSeverity']+x['boneGuard']['severity']+x['guard']['severity'] for x in q['groups'])+q['cross']['severity'])
sizes=[ns['N']*3 for ns in Gs];offset=np.cumsum([0]+sizes)
def flatten(Y):return np.concatenate([y.ravel()for y in Y])
def stepper(prev,t):
 data=[ns['prepare'](y,t)for ns,y in zip(Gs,prev)];seed=[p[0]for p in data];q=metrics(seed,t)
 if good(q):return seed,q,0
 def unpack(x):return [ns['project'](x[offset[i]:offset[i+1]].reshape(ns['N'],3),data[i][1]) for i,ns in enumerate(Gs)]
 def obj(x):
  Y=unpack(x);vals=[];gr=[]
  for i,ns in enumerate(Gs):
   v,G=data[i][2](x[offset[i]:offset[i+1]]);vals.append(v);gr.append(G.reshape(ns['N'],3))
  st,G=cross(Y,t,True);cw=120.
  return sum(vals)+cw*st['severity']/36,flatten([a+cw*ns['gradproject'](b)/36 for a,b,ns in zip(gr,G,Gs)])
 best=seed;bestq=q;it=0
 class Stop(Exception):pass
 def cb(x):
  nonlocal best,bestq,it
  it+=1
  if it%5:return
  y=unpack(x);q=metrics(y,t)
  if key(q)<key(bestq):best,bestq=y,q
  if good(q):best,bestq=y,q;raise Stop
 try:
  opt=minimize(obj,flatten(seed),jac=True,method='L-BFGS-B',callback=cb,options={'maxiter':int(os.environ.get('QA_COUPLED_ITERS','600')),'ftol':1e-13,'gtol':1e-7,'maxcor':10,'maxls':25})
  z=unpack(opt.x);q=metrics(z,t)
  if key(q)<key(bestq):best,bestq=z,q
 except Stop:pass
 return best,bestq,it
t=0.;Y=[ns['node'].copy()for ns in Gs];step=.125;hist=[];tag='lat135-coupled-fixed0730'
if os.environ.get('QA_RESUME'):
 f=O/(tag+'-scaffold.npz');j=O/(tag+'-scaffold.json');q=json.load(open(j));z=np.load(f);assert H(f.read_bytes())==q['fileSHA'] and q['ledgerSHA']==H((R/'lat135-cross-separator-ledger0730.json.gz').read_bytes()) and not q['releaseReady']
 t=float(q['fraction']);Y=[z['field7'].copy(),z['field8'].copy()];assert [H(y.tobytes())for y in Y]==q['fieldSHAs'];assert all(np.array_equal(z['lo'+str(c)],ns['lo']) and np.array_equal(z['n'+str(c)],ns['n']) and np.array_equal(z['sourceIndices'+str(c)],ns['ix'])for c,ns in zip([7,8],Gs))
 assert good(metrics(Y,t)) and all(np.max(np.abs(ns['V']@y[ns['support']]-ns['targets'](t)[0]))<1e-8 for ns,y in zip(Gs,Y));hist=q['history'];step=min(.125,float(q['lastStep'])*1.5);print('RESUME COUPLED',t,flush=True)
assert good(metrics(Y,t))
def save():
 q=metrics(Y,t);assert good(q);d=[ns['targets'](t)[0]for ns in Gs];assert all(np.max(np.abs(ns['V']@y[ns['support']]-target))<1e-8 for ns,y,target in zip(Gs,Y,d))
 f=O/(tag+'-scaffold.npz');tmp=f.with_name(f.stem+'-tmp.npz');np.savez_compressed(tmp,field7=Y[0],field8=Y[1],lo7=Gs[0]['lo'],lo8=Gs[1]['lo'],n7=Gs[0]['n'],n8=Gs[1]['n'],sourceIndices7=Gs[0]['ix'],sourceIndices8=Gs[1]['ix']);tmp.replace(f)
 j=O/(tag+'-scaffold.json');tmp=j.with_suffix('.tmp');tmp.write_text(json.dumps(dict(scope=__doc__,fraction=t,lastStep=step,metrics=q,history=hist,fileSHA=H(f.read_bytes()),fieldSHAs=[H(y.tobytes())for y in Y],ledgerSHA=H((R/'lat135-cross-separator-ledger0730.json.gz').read_bytes()),releaseReady=False),indent=2));tmp.replace(j)
while t<1-1e-12:
 nxt=min(t+step,1.);y,q,it=stepper(Y,nxt);ok=good(q);hist.append(dict(t=nxt,step=step,accepted=ok,iterations=it,metrics=q));print('COUPLED',round(nxt,5),ok,'material',[x['badTets']for x in q['groups']],'mono',[x['monotoneBadTets']for x in q['groups']],'bone',[x['boneGuard']['violations']for x in q['groups']],'cross',q['cross'],'iter',it,'sec',round(time.time()-start,1),flush=True)
 if ok:t=nxt;Y=y;save();step=min(.125,step*1.5)
 else:step*=.5
 if step<1/256 or time.time()-start>float(os.environ.get('QA_TIME_CAP','450')):break
(O/(tag+'.json')).write_text(json.dumps(dict(scope=__doc__,reached=t,history=hist,final=metrics(Y,t),releaseReady=False),indent=2))

if t==1:
 for c,ns,y in zip([7,8],Gs,Y):
  d,des=ns['targets'](1);j,w=ns['g'].weights(ns['g'].X[ns['ix']],ns['lo'],ns['n'],ns['h']);pos=(np.einsum('ij,ijk->ik',w,y[j])*ns['g'].S).astype('<f4');assert np.array_equal(pos[np.searchsorted(ns['ix'],ns['pin'])],(des*ns['g'].S).astype('<f4'));f=O/(tag+'-g'+str(c)+'.npz');np.savez_compressed(f,lo=ns['lo'],n=ns['n'],step=ns['h'],field=y,sourceIndices=ns['ix'],position=pos,retained=ns['occ'],boundary=ns['bound'],referenceRotation=ns['R'](1));f.with_suffix('.json').write_text(json.dumps(dict(scope=__doc__,angle=135,group=c,mode='fixed',reached=1,phase=ns['phase'],h=ns['h'],fieldSHA=H(y.tobytes()),fileSHA=H(f.read_bytes()),positionSHA=H(pos.tobytes()),final=ns['met'](y,1),cross=cross(Y,1),releaseReady=False),indent=2))
