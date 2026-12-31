"""Coupled mixed-resolution source chart diagnostic. Fresh independently
material-feasible mathematical local initializations, no accepted whole
body. Re-evaluate prior/current contact witnesses using exact source
locations (not cross-layout child IDs). All owner rows, material limits,
and true guarded sliding constraints retained. Independent full contact
audit and actual visuals required, never release claims.
"""
from pathlib import Path
from types import SimpleNamespace
import numpy as np,json,gzip,sys,os,importlib.util,time
P=Path('research/20261231-1000');C=Path('research/20261231-1030');D=Path('../grid1000');O=Path('../grid1100')
def load(n,path):
 s=importlib.util.spec_from_file_location(n,path);m=importlib.util.module_from_spec(s);s.loader.exec_module(m);return m
mat=load('mat',P/'component-material1000.py');p=mat.p;g=p.g;tm=load('tm',C/'tangent-step1030.py');vg=load('vg',C/'visible-guide-objective1030.py');sg=load('sg',C/'sliding-coupled-patch1030.py');bm=load('bm',C/'refresh-bone-planes1030.py')
mode=sys.argv[1];steps=int(sys.argv[2]);weight=float(sys.argv[3]);h7=float(sys.argv[4])if len(sys.argv)>4 else 8.;phase7=(1,1,0)if h7==8 else (0,1,0);tag=f'jointguard-{mode}-h{h7:g}-w{weight:g}'
charts={};fields={};start=time.time()
for c in [0,7,8]:
 h=h7 if c==7 else 16.;phase=phase7 if c==7 else (0,0,0);pt=''.join(map(str,phase))
 # For guarded slide, a new certified fixed local continuation may be
 # mathematically projected onto the release rows and guard applied. This
 # is not a detached slide or accepted body. If guard fails, abort.
 seedMode='fixed'
 name=f'cont-g{c}-{seedMode}-h{h:g}-p{pt}.npz'
 if not (O/name).exists():raise FileNotFoundError(name)
 a=np.load(O/name);seed=a['field'];q=json.load(open(O/(Path(name).stem+'-exact-material.json')));assert q['allPassed'] and q['fieldSHA']==g.H(seed.tobytes())
 lo,n,node,ix,pin,po,support,V,d,info=p.constraint(c,'fixed' if c==0 else mode,h,phase,90);assert info['targetResidualMm']<5e-8
 assert np.array_equal(lo,a['lo'])and np.array_equal(n,a['n'])and np.array_equal(ix,a['sourceIndices'])
 N=len(node);occ=a['retained'];boundary=a['boundary'];allia,allib=g.tetra_edges(n);active=np.tile(occ.ravel(),6);surf=np.tile(boundary.ravel(),6)[active];ia,ib=allia[active],allib[active]
 class Chart:
  def __init__(self):self.c=c;self.h=h;self.lo=lo;self.n=n;self.ix=ix;self.pin=pin;self.po=po;self.support=support;self.V=V;self.d=d;self.N=N;self.ia=ia;self.ib=ib;self.occ=occ;self.boundary=boundary;self.surf=surf
  def project(self,Y):
   r=Y.copy();r[self.support]+=self.V.T@(self.d-self.V@r[self.support]);return r
  def gradproject(self,G):
   r=G.copy();r[self.support]-=self.V.T@(self.V@r[self.support]);return r
  def scatter(self,j,w,gg):
   val=(w[:,:,None]*gg[:,None,:]).reshape(-1,3);return np.stack([np.bincount(j.ravel(),weights=val[:,k],minlength=self.N)for k in range(3)],1)
 ch=Chart();charts[c]=ch;fields[c]=ch.project(seed)
offset=np.cumsum([0]+[ch.N for ch in charts.values()])
def flatten(D):return np.concatenate(list(D.values())).ravel()
def split(v):return {c:ch.project(v.reshape(-1,3)[offset[i]:offset[i+1]])for i,(c,ch)in enumerate(charts.items())}
m=SimpleNamespace(mode=mode,g=g,h=16.,charts=charts,offset=offset,flatten=flatten)
activeNodes=[]
for ch in charts.values():
 v=np.zeros(ch.N,bool);v[ch.ia.ravel()]=True;v[ch.ib.ravel()]=True;v[ch.support]=True;activeNodes.append(v)
m.activeNodes=np.concatenate(activeNodes)
# Different resolutions: each material differential uses its own mm scale.
ts=(C/'tangent-step1030.py').read_text().replace('m.g.J(F,ch.ia,ch.ib,m.h)','m.g.J(F,ch.ia,ch.ib,ch.h)').replace('grad[j].T/m.h','grad[j].T/ch.h').replace("bounds=(-trust,trust)","bounds=[(-trust,trust)if v else (0.,0.)for v in np.repeat(m.activeNodes,3)]")
boneRows='\n # Bone point witness constraints (current source-indexed signed depth).\n for c,ch in m.charts.items():\n  _,_,_,ids,j,w=m.maps[c]\n  for i in range(len(ids)):\n   k=ids[i];raw=m.boneRaw[k]\n   if raw<-.25 or np.linalg.norm(m.pn[k])<1e-10:continue\n   cols=(3*(j[i]+off[c])[:,None]+np.arange(3)).ravel()\n   grad=(-w[i,:,None]*m.pn[k]).ravel()\n   lim=max(0.,-raw)-.0002 if raw<-.0002 else 0.\n   inequality(cols,grad,lim)\n'
ts=ts.replace(' A=coo_matrix((vu,(ru,cu)),shape=(len(rhs),N)).tocsr();',boneRows+' A=coo_matrix((vu,(ru,cu)),shape=(len(rhs),N)).tocsr();')
exec(compile(ts,'mixed-material-and-bone-witness-LP','exec'),tm.__dict__)
# Guard and source projection each use chart-specific h; wrapper m objects
# give physical point mappings, not common-grid assumptions.
class View:
 def __init__(self,ch):self.mode=mode;self.g=g;self.h=ch.h
guards={};visibles={}
for c,ch in charts.items():
 mv=View(ch);visibles[c]=vg.VisibleGuide(mv,ch)
 if mode=='slide' and c in [7,8]:
  os.environ['SLIDE_RESERVE_TIGHTEN']='.005';guards[c]=sg.Guard(mv,c,ch,20 if c==7 else 40)
# Independent complete source-separated parent ledgers from old and mixed
# charts. Child coordinates used only in their own source layout.
paths=[D/('part90-fixed'if mode=='fixed'else 'part90-guarded-slide'),O/f'local-{mode}-h12-p010-part',O/f'local-{mode}-h8-p110-part'];allpts=[];allaxis=[];ids=[]
for path in paths:
 if not (path/'intergroup-witness.json.gz').exists():continue
 r=json.load(gzip.open(path/'intergroup-witness.json.gz'));rec=json.load(open(path/'receipt.json'));assert r['positionSHA']==rec['decodedSHA']
 X=np.fromfile(path/f'{mode}-source-mm.bin','<f8').reshape(-1,3);assert g.H(X.tobytes())==rec['sourceMmSHA']
 n0=len(allpts);w=r['witnesses'];cv=np.array([a['childVertices']for a in w]);G=np.array([a['groups']for a in w]);valid=np.array([a['separatingAxis']is not None for a in w]);cv=cv[valid];G=G[valid];axis=np.array([a['separatingAxis']for a in w if a['separatingAxis']is not None])
 xx=X[cv];cc=np.repeat(G[:,:,None],3,axis=2);allpts.append(np.concatenate([cc[:,:,:,None],xx],axis=3));allaxis.append(axis)
A=np.concatenate(allpts);prior=np.concatenate(allaxis);unique,iv=np.unique(A.reshape(-1,4),axis=0,return_inverse=True);pair=iv.reshape(A.shape[:3]);W0=unique[:,1:];group=unique[:,0].astype(int)
# Discard exact duplicate child pair source geometry, not differing witness
# locations on the same parent pair.
s0=np.sort(pair,axis=2).reshape(-1,6);sw=np.array([tuple(v[:3])>tuple(v[3:])for v in s0]);s0[sw]=s0[sw][:,np.r_[np.arange(3,6),np.arange(3)]];_,sel=np.unique(s0,axis=0,return_index=True);pair=pair[sel];prior=prior[sel]
# Refresh all point witnesses from actual previously rejected fields.
planeFiles=[D/f'contact-planes90-{mode}.npz',D/f'extra-contact-planes1030-{mode}.npz',*sorted(O.glob('contact-planes1100-*.npz'))]
planes=[np.load(p)for p in planeFiles];z=np.unique(np.concatenate([np.rec.fromarrays([r['indices'],r['bone']],names='idx,bone')for r in planes]));m.planes={'bone':z['bone']};m.pi=z['idx'];m.pn=np.zeros((len(z),3));m.pr=np.zeros(len(z));m.maps={}
for c,ch in charts.items():
 s=np.flatnonzero(group==c);j,w=g.weights(W0[s],ch.lo,ch.n,ch.h);t=np.flatnonzero(g.grp[m.pi]==c);pj,pw=g.weights(g.X[m.pi[t]],ch.lo,ch.n,ch.h);m.maps[c]=(s,j,w,t,pj,pw)
bones=bm.DynamicBones(m)
def positions(Y):
 W=W0.copy()
 for c,ch in charts.items():
  s,j,w,t,pj,pw=m.maps[c];W[s]=np.einsum('ij,ijk->ik',w,Y[c][j])
 return W
def choose(Y):
 W=positions(Y);A=W[pair[:,0]];B=W[pair[:,1]];E=A[:,[1,2,0]]-A;G=B[:,[1,2,0]]-B;N=np.cross(E[:,0],E[:,1]);M=np.cross(G[:,0],G[:,1]);cross=np.cross(E[:,:,None,:],G[:,None,:,:]).reshape(-1,9,3);axes=np.concatenate([N[:,None,:],M[:,None,:],cross,np.cross(N[:,None,:],E),np.cross(M[:,None,:],G),prior[:,None,:]],axis=1);norm=np.linalg.norm(axes,axis=-1);ok=norm>1e-10;axes/=np.maximum(norm[:,:,None],1e-10)
 ap=np.einsum('ivd,iad->iva',A,axes);bp=np.einsum('ivd,iad->iva',B,axes);d0=ap.max(1)-bp.min(1);d1=bp.max(1)-ap.min(1);d0[~ok]=np.inf;d1[~ok]=np.inf;d=np.concatenate([d0,d1],1);k=d.argmin(1);r=np.arange(len(k));i=k%axes.shape[1];v=axes[r,i];v[k>=axes.shape[1]]*=-1
 return v
def constraints(Y,axis):
 W=positions(Y);pv=bones.points(Y);vals=np.einsum('ijkd,id->ijk',W[pair],axis);i0=vals[:,0].argmax(1);i1=vals[:,1].argmin(1);k=np.arange(len(pair));gap=np.maximum(vals[k,0,i0]-vals[k,1,i1]+.02,0);d=np.maximum(m.pr-np.einsum('ij,ij->i',m.pn,pv),0);return gap,d,i0,i1
def depths(Y):
 points=bones.points(Y);dp=np.zeros(len(points))
 for name,k,di,poly,rot,p,rest,target in bones.rows:
  x=rot.inv().apply(points[k]-p)+rest;dp[k]=np.maximum(target-bones.signed(di,x),0)
 return dp
def met(Y):
 a=choose(Y);gap,d,_,_=constraints(Y,a);groups={c:mat.metrics(g.J(Y[c],ch.ia,ch.ib,ch.h),ch.surf)for c,ch in charts.items()};sl={c:v.measure(Y[c])for c,v in guards.items()};v={c:vv.measure(Y[c])for c,vv in visibles.items()};bone=bones.refresh(Y,False);gs=sum(x['squared']for x in v.values());n=sum(x['samples']for x in v.values())
 return {'materialBad':sum(x['badTets']for x in groups.values()),'negativeDet':sum(x['negativeDetTets']for x in groups.values()),'slideFailures':sum(x['patchGapCount']+x['signedDepthCount']for x in sl.values()),'material':groups,'slide':sl,'visibleGuide':v,'visibleRMSmm':float(np.sqrt(gs/n)),'satDeficits':int((gap>.02).sum()),'satSeverity':float(np.dot(gap,gap)),**bone,'objective':float(np.dot(gap,gap)+weight*bone['actualWitnessDepthSeverity']+.2*gs)}
def good(q):return not(q['materialBad'] or q['slideFailures'])
Y=fields;old=met(Y);assert good(old),{k:old[k]for k in ['materialBad','slideFailures']};history=[{'iteration':0,**old}];movement={}
for c,guard in guards.items():movement[c]=np.einsum('ij,ijk->ik',guard.pw,Y[c][guard.pj])
trust=.4;stable=0
for it in range(1,steps+1):
 old=met(Y);oldDepth=depths(Y);axis=choose(Y);bones.refresh(Y,True);m.boneRaw=m.pr-np.einsum('ij,ij->i',m.pn,bones.points(Y));gap,d,i0,i1=constraints(Y,axis);k=np.arange(len(pair));v0=pair[k,0,i0];v1=pair[k,1,i1];grad=2*gap[:,None]*axis;Wgrad=np.stack([np.bincount(v0,weights=grad[:,j],minlength=len(W0))-np.bincount(v1,weights=grad[:,j],minlength=len(W0))for j in range(3)],1);pg=-2*weight*d[:,None]*m.pn;G={}
 for c,ch in charts.items():
  s,j,w,t,pj,pw=m.maps[c];_,g0=visibles[c].objective(Y[c],.2);G[c]=ch.gradproject(ch.scatter(j,w,Wgrad[s])+ch.scatter(pj,pw,pg[t])+ch.h**2*g0)
 delta,lp=tm.lp_direction(m,Y,G,guards,trust=trust,interior=.001)
 if delta is None:history.append({'iteration':it,'lp':lp,'alpha':0,**old});break
 x=flatten(Y);alpha=1.;ok=False
 for _ in range(13):
  trial=split(x+alpha*delta);q=met(trial)
  dp=depths(trial);new=int(((dp>.02)&(oldDepth<=.02)).sum());worse=int(((dp>oldDepth+1e-5)&(oldDepth>.02)).sum())
  if good(q) and not new and q['actualWitnessDepthSeverity']<=old['actualWitnessDepthSeverity']+1e-8 and q['objective']<old['objective']-1e-7:ok=True;break
  alpha/=2
 if ok:Y=trial;stable=0
 else:q=old;alpha=0.;stable+=1;trust*=.5
 history.append({'iteration':it,'lp':lp,'alpha':alpha,'newAdverseAgainstPrevious':new if ok else 0,'persistingWorseAgainstPrevious':worse if ok else 0,**q})
 print(mode,'i',it,'alpha',alpha,'guide',round(q['visibleRMSmm'],3),'bone',q['actualWitnessDepthDeficits'],'sat',q['satDeficits'],'sec',round(time.time()-start,1),flush=True)
 if stable>=3:break
files=[];combined=g.X0.copy()
for c,ch in charts.items():
 j,w=g.weights(g.X[ch.ix],ch.lo,ch.n,ch.h);pos=(np.einsum('ij,ijk->ik',w,Y[c][j])*g.S).astype('<f4');dest=g.X[ch.pin].copy()
 for k in [1,2]:dest[ch.po==k]=g.transform(g.X[ch.pin[ch.po==k]],k,g.rigs[90])
 assert np.array_equal(pos[np.searchsorted(ch.ix,ch.pin)],(dest*g.S).astype('<f4'));combined[ch.ix]=pos
 f=O/f'{tag}-g{c}.npz';np.savez_compressed(f,lo=ch.lo,n=ch.n,step=ch.h,field=Y[c],sourceIndices=ch.ix,position=pos,retained=ch.occ,boundary=ch.boundary);files.append({'group':c,'file':f.name,'sha':g.H(f.read_bytes()),'fieldSHA':g.H(Y[c].tobytes()),'pinF32Exact':True})
combined.tofile(O/(tag+'.f32'))
for c,guard in guards.items():movement[c]=np.linalg.norm(np.einsum('ij,ijk->ik',guard.pw,Y[c][guard.pj])-movement[c],axis=1).tolist()
rep={'scope':__doc__,'mode':mode,'h7':h7,'weight':weight,'initial':history[0],'best':met(Y),'history':history,'files':files,'combinedSHA':g.H(combined.tobytes()),'witnessCount':len(pair),'boneWitnessCount':len(z),'slideRelativeFixedMovement':movement,'seconds':time.time()-start,'releaseReady':False};(O/(tag+'.json')).write_text(json.dumps(rep,indent=2));print('DONE',tag,rep['seconds'],flush=True)
