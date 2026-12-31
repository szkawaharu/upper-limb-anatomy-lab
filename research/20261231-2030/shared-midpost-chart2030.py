"""Common ambient source chart for middle and posterior deltoid at 135.
Separate muscles retain exact original material/topology and original
true raw+virtual source owners. Shared injective map, if independently
verified, prevents new intersections between these two original
source-separated surfaces without arbitrarily moving attachment points.
This is a distinct research candidate, not a released or clinical model."""
from pathlib import Path
import numpy as np,itertools,sys,json,hashlib,time
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import splu
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid2030');P=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();h=float(sys.argv[1]);phase=tuple(map(float,sys.argv[2].split(',')));ts=time.time();a=135
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-1000/component-grid-area1000.py').read_text();exec(s[s.index('def met('):s.index('g.metrics=met')])
sr=json.load(open(R/'receipt.json'));raw=json.load(open(P/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];A=rig['scapula'];B=rig['humerus'];RA=Rotation.from_quat(A['q']);RB=Rotation.from_quat(B['q']);ta=np.asarray(A['p'])/S-RA.apply(np.asarray(A['rest'])/S);tb=np.asarray(B['p'])/S-RB.apply(np.asarray(B['rest'])/S)
rel=RA.inv()*RB;tr=RA.inv().apply(tb-ta);omega=rel.as_rotvec();th=np.linalg.norm(omega)
def rigid(X,k):return (RA.apply(X)+ta)if k==0 else(RB.apply(X)+tb)
parts=[]
for k in ['v60DeltMid','v60DeltPost']:
 r=next(x for x in raw['rows']if x['id']==k);s0=next(x for x in sr['source']if x['id']==k);f=s0['files'];assert r['a']=='scapula'and r['b']=='humerus'and r['sourceExact']and r['materialOK']
 X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;F=np.fromfile(P/f'{k}-faces.bin','<u4').reshape(-1,3);p=np.fromfile(P/f'{k}-parent.bin','<u4');w=np.fromfile(R/'reference'/f['weights']['name'],'<f4').astype(float);c=np.fromfile(R/'reference'/f['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;Q=np.fromfile(R/pose['files'][k]['name'],'<f4').reshape(-1,3).astype(float)/S
 area=np.linalg.norm(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]),axis=1)/2;mass=np.bincount(F.ravel(),weights=np.repeat(area/3,3),minlength=len(X));mass*=1000./mass.sum()
 W=w[p];guide=X+Q[p]-c[p];Aall=np.r_[X,c];wall=np.r_[W,w];guide=np.r_[guide,Q];mm=np.r_[mass,np.full(len(c),200./len(c))]
 for o in [0,1]:guide[wall==o]=rigid(Aall[wall==o],o)
 parts.append(dict(k=k,raw=X,virtual=c,faces=F,points=Aall,weight=wall,guide=guide,mass=mm))
Xall=np.concatenate([p['points']for p in parts]);wAll=np.concatenate([p['weight']for p in parts]);massAll=np.concatenate([p['mass']for p in parts]);stockGuide=np.concatenate([p['guide']for p in parts])
lo=np.floor((Xall.min(0)-np.asarray(phase)*h)/h)*h+np.asarray(phase)*h-h;hi=np.ceil((Xall.max(0)-np.asarray(phase)*h)/h)*h+np.asarray(phase)*h+h;n=np.rint((hi-lo)/h).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T*h+lo;N=len(node);j,w=weights(Xall,lo,n,h)
fixedGroups=[np.unique(j[wAll==o][w[wAll==o]>1e-12])for o in [0,1]];assert not np.intersect1d(*fixedGroups).size;fixed=np.union1d(*fixedGroups);free=np.setdiff1d(np.arange(N),fixed);ownerRef=np.empty_like(node)
for o in [0,1]:ownerRef[fixedGroups[o]]=rigid(node[fixedGroups[o]],o)
# Scalar coordinate along separation of measured owner-support source groups.
ax=node[fixedGroups[1]].mean(0)-node[fixedGroups[0]].mean(0);ax/=np.linalg.norm(ax);v=node@ax;lo0=v[fixedGroups[0]].max();hi0=v[fixedGroups[1]].min();assert hi0>lo0
ctr=Xall.mean(0);K=np.array([[0,-omega[2],omega[1]],[omega[2],0,-omega[0]],[-omega[1],omega[0],0.]]);K2=K@K;Jr=np.eye(3)+(1-np.cos(th))/th**2*K+(th-np.sin(th))/th**3*K2;vel=np.linalg.solve(Jr,rel.apply(ctr)+tr-ctr)
def screw(X,w):
 q=w[:,None,None];M=Rotation.from_rotvec(w[:,None]*omega);delta=(q*np.eye(3)+(1-np.cos(th*q))/th**2*K+(th*q-np.sin(th*q))/th**3*K2)@vel;return RA.apply(M.apply(X-ctr)+ctr+delta)+ta
def buildRef(w,mode):
 if mode=='screw':Y=screw(node,w)
 else:Y=(1-w[:,None])*rigid(node,0)+w[:,None]*rigid(node,1)
 Y[fixed]=ownerRef[fixed];return Y
T=(RA*Rotation.from_rotvec(.5*omega)).as_matrix();ia,ib=tetra_edges(n);K0=graph(ia,ib,N);aa=ia.ravel();bb=ib.ravel();W=coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),N)).tocsr();L=W.T@diags(massAll)@W
def assess(Y):
 A0=J(Y,ia,ib,h);r=met(A0);V=T.T@A0;ev=np.linalg.eigvalsh((V+V.transpose(0,2,1))*.5)[:,0];r.update(monoMin=float(ev.min()),monoBad=int((ev<.012).sum()));P0=W@Y
 r['stockRMSMm']=float(np.sqrt(np.mean(np.sum((P0-stockGuide)**2,axis=1))))
 for o in [0,1]:assert np.array_equal((P0[wAll==o]*S).astype('<f4'),(rigid(Xall[wAll==o],o)*S).astype('<f4'))
 return r
def good(r):return not(r['badTets']or r['monoBad'])
def projM(A0):
 C=proj(A0);M=T.T@C;ev=np.linalg.eigvalsh((M+M.transpose(0,2,1))*.5)[:,0];k=np.clip((.03-ev)/np.maximum(1-ev,1e-12),0,1);return C*(1-k[:,None,None])+T*k[:,None,None]
refs=[]
for mode in ['screw','linear']:
 for span in [0.,.1,.2,.35]:
  x=np.clip((v-lo0-span*(hi0-lo0))/(max(.001,(1-2*span)*(hi0-lo0))),0,1)
  for smooth in ['linear','smoothstep','cosine']:
   wt=x if smooth=='linear'else(x*x*(3-2*x)if smooth=='smoothstep'else(.5-.5*np.cos(np.pi*x)))
   Y=buildRef(wt,mode);rr=assess(Y);refs.append((rr,Y,dict(mode=mode,span=span,smooth=smooth,metrics=rr)))
refs.sort(key=lambda x:(x[0]['badTets']+x[0]['monoBad'],x[0]['stockRMSMm']))
base,ref,_=refs[0];best=ref.copy();bestQ=base;print('shared mid/post',h,phase,'nodes',N,'tets',len(ia),'fixed',len(fixed),'owner span',hi0-lo0,'initial',base,flush=True)
# Use material projection to establish feasibility first, then improve
# stock proximity. This is research only, independently verify all gates.
# Mid and posterior true source owners are disjoint, never reassign.
target=stockGuide.copy()
# Preserve posterior checked shape as alternate soft source guide to avoid
# blindly chasing invalid stock/mixed geometry.
seed='deltpost-a135-h12-mix0.25-1900-stockguard1900-screen1930-backtrack90-adaptive1930-quad2000-none-latest-t1-w0.05-m0.003-snapshot1000-atten3-2000-contact-priority2000'
z=np.load(D/(seed+'.npz'));p=parts[1];j0,w0=weights(p['points'],z['lo'],z['n'],float(z['step']));checked=np.einsum('ij,ijk->ik',w0,z['field'][j0]);mix=float(sys.argv[3])if len(sys.argv)>3 else .5;target[len(parts[0]['points']):]=(1-mix)*checked+mix*target[len(parts[0]['points']):]
for o in [0,1]:target[wAll==o]=rigid(Xall[wAll==o],o)
rhs0=W.T@(massAll[:,None]*target);mu=1e-5;tag=f'shared-midpost-a135-h{h:g}-p{int(phase[0]*2)}{int(phase[1]*2)}{int(phase[2]*2)}-m{mix:g}-2030';history=[];valid=good(bestQ)
def score(Y):return float(np.sum(massAll[:,None]*(W@Y-target)**2))
bestScore=score(best)
for wt in [0.,.01,.04,.12,.3,.8]:
 LL=K0+wt*L+diags(np.full(N,mu));fac=splu(LL[free][:,free].tocsc());fixedTerm=LL[free][:,fixed]@ownerRef[fixed];B0=wt*rhs0+mu*ref;Y=best.copy();dual=np.zeros((len(ia),3,3))
 for it in range(1,501):
  A0=J(Y,ia,ib,h);C=projM(A0+dual);tar=(C-dual).transpose(0,2,1).reshape(-1,3)*h;rhs=np.stack([np.bincount(bb,weights=tar[:,i],minlength=N)-np.bincount(aa,weights=tar[:,i],minlength=N)for i in range(3)],1)+B0;Y[free]=fac.solve(rhs[free]-fixedTerm);Y[fixed]=ownerRef[fixed];dual+=J(Y,ia,ib,h)-C
  if it%25==0 or it==1:
   q=assess(Y);sc=score(Y)
   if (good(q)and (not valid or sc<bestScore))or(not valid and q['badTets']+q['monoBad']<bestQ['badTets']+bestQ['monoBad']):
    best=Y.copy();bestQ=q;bestScore=sc;valid=good(q)
   elif valid and q['badTets']<len(ia)*.015:
    for alpha in [.1,.25,.5,.75,.9]:
     u0=best+alpha*(Y-best);u0[fixed]=ownerRef[fixed];q0=assess(u0);sc0=score(u0)
     if good(q0)and sc0<bestScore:best=u0.copy();bestQ=q0;bestScore=sc0
   history.append(dict(weight=wt,iteration=it,raw=q,best=bestQ,bestScore=bestScore))
  if it%100==0:print('shared',wt,it,'raw',q['badTets'],q['monoBad'],'best',bestQ['badTets'],bestQ['monoBad'],'stockRMS',bestQ['stockRMSMm'],'seconds',round(time.time()-ts),flush=True)
  if time.time()-ts>480:break
 out=D/(tag+'.npz');np.savez_compressed(out,lo=lo,n=n,step=h,field=best,referenceRotation=T,pinScapula=fixedGroups[0],pinHumerus=fixedGroups[1]);m=dict(scope=__doc__,tag=tag,h=h,phase=phase,ownerRawVirtualCounts=[dict(muscle=p['k'],rawScapula=int((p['weight'][:len(p['raw'])]==0).sum()),rawHumerus=int((p['weight'][:len(p['raw'])]==1).sum()),virtualScapula=int((p['weight'][len(p['raw']):]==0).sum()),virtualHumerus=int((p['weight'][len(p['raw']):]==1).sum()))for p in parts],pins=[len(x)for x in fixedGroups],initial=base,initialComparisons=[x[2]for x in refs],best=bestQ,history=history,fieldSHA=H(best.tobytes()),fileSHA=H(out.read_bytes()),releaseReady=False);(G/(tag+'.json')).write_text(json.dumps(m,indent=2));print('stage',wt,bestQ,flush=True)
 if time.time()-ts>480:break
print(tag,'DONE',valid,bestQ,flush=True)
