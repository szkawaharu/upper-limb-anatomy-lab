"""Strict local 87 degree serratus self-intersection repair, two exact
witness clusters, source-transported separating directions including shared
vertices, prospective self/lat guards, same source pins. Research only."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util
from fractions import Fraction as Q
from scipy.spatial import cKDTree
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
import vtk
R=Path('research');D=Path('../../work0730/results');O=Path('../results');S=.00555;N=lambda x:np.linalg.norm(x,axis=-1);H=lambda b:hashlib.sha256(b).hexdigest();EPS=1e-7
s=(R/'pec_three_exact_contact1230.py').read_text();exec(compile(s[s.index('def add('):s.index('# Reuse original source')],'exact rational helper','exec'));s=(R/'four90-pair0330.py').read_text();exec(compile(s[s.index('def sat('):s.index('# Independent tiny brute-force')],'source SAT helper','exec'))
q=np.load(O/'serratus-native-repaired-870700.npz');X=q['restF32'].astype(float)/S;F=q['faces'].astype(int);Y0=q['positionsF32'];fixed=q['classes']!=0
seed=D/'combined-serr-self0730.npz';assert H(seed.read_bytes())=='181dc5569bbc5d92d1de0f8e63be54160210fa06e91f87f3506718ed2148df38';p=np.load(seed);nlat=int(p['latCount']);I=p['index']>=nlat;raw=Y0.copy();raw[p['index'][I]-nlat]=p['position'][I];Y=raw.astype(float)/S
P=Path('/tmp/native-lat-field0200');m=json.load(open(P/'manifest.json'));f=m['files']['faces'];b=(P/f['file']).read_bytes();assert H(b)==f['sha256'];LF=np.frombuffer(b,'<u4').reshape(-1,3)
L=np.fromfile('/tmp/native-lat-lower0630/87.f32','<f4').reshape(-1,3);L[p['index'][~I]]=p['position'][~I];L=L.astype(float)/S
sp=importlib.util.spec_from_file_location('shared_exact',D/'exact-shared-feature1830.py');shared=importlib.util.module_from_spec(sp);sp.loader.exec_module(shared)
r=json.load(open(D/'whole-serratus-self0730.json'))['rows'][-1];assert r['poseSHA']==H(raw.tobytes());P0=set(map(tuple,r['pairs']));S0=set(map(tuple,r['sharedPairs']));pairs=sorted(P0|S0)
edge=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Le=N(X[edge[:,1]]-X[edge[:,0]]);Ae=N(np.cross(X[F[:,1]]-X[F[:,0]],X[F[:,2]]-X[F[:,0]]));n=len(X)
def axes(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);v=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None,:]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],1);ln=N(v);v=v/np.maximum(ln[:,:,None],1e-30);return np.concatenate([v,-v],1),np.concatenate([ln,ln],1)
def gap(A,B,d):return np.einsum('nvi,nki->nkv',A-A[:,0:1],d).min(2)-np.einsum('nvi,nki->nkv',B-A[:,0:1],d).max(2)
def best_axis(A,B):
 d,l=axes(A,B);g=gap(A,B,d);g[l<1e-12]=-np.inf;ii=g.argmax(1);return d[np.arange(len(ii)),ii],g[np.arange(len(ii)),ii]
def frame(t):
 u=t[1]-t[0];u/=max(N(u),1e-30);v=np.cross(u,t[2]-t[0]);v/=max(N(v),1e-30);return np.stack([u,np.cross(v,u),v],1)
def target_axis(a,b,mode):
 ca=np.intersect1d(a,b);ar=X[a];br=X[b];ap=Y[a];bp=Y[b];na,_=axes(ar[None],br[None]);na=na[0];np_,_=axes(ap[None],bp[None]);np_=np_[0]
 def score(A,B,axis):
  if not len(ca):return (A@axis).min()-(B@axis).max()
  o=Y[ca[0]] if A is ap else X[ca[0]]
  return min(((A[~np.isin(a,ca)]-o)@axis).min(),(-((B[~np.isin(b,ca)]-o)@axis)).min())
 j=max(range(len(na)),key=lambda i:score(ar,br,na[i]));ref=na[j];r0=frame(ap)@frame(ar).T@ref;r1=frame(bp)@frame(br).T@ref;rr=r0+r1;rr/=max(N(rr),1e-30)
 cand=[r0,r1,rr,*np_]
 if mode=='source':cand=[u for u in cand if u@rr>.2 and N(u)>.9]
 else:cand=[u for u in cand if N(u)>.9]
 return max(cand,key=lambda u:score(ap,bp,u))
def vol(v):
 a=v[F]-X.mean(0);return float(np.einsum('ij,ij->i',a[:,0],np.cross(a[:,1],a[:,2])).sum()/6)
vr=vol(X);vg0=vol(Y)
def metrics(z):
 e=N(z[edge[:,1]]-z[edge[:,0]])/Le;a=N(np.cross(z[F[:,1]]-z[F[:,0]],z[F[:,2]]-z[F[:,0]]))/Ae;return {'edgeBad':int(((e<.5)|(e>2)).sum()),'faceBad':int(((a<.5)|(a>2)).sum()),'volume':vol(z)/vr}
def affected_self(z,active):
 af=np.flatnonzero(active[F].any(1));nf=np.flatnonzero(~active[F].any(1));t=z[F];v=(z*S).astype('<f4');h={k for k in P0 if not np.isin(k,af).any()};u=set()
 for ia,ib in [(af,np.arange(len(F))),(nf,af)]:
  if not len(ia)or not len(ib):continue
  for ii,jj in broad(t[ia],t[ib]):
   i=ia[ii];j=ib[jj];ok=(i!=j)&~(F[i,:,None]==F[j,None,:]).any((1,2));i=i[ok];j=j[ok]
   ok=sat(t[i],t[j])<=EPS
   for a,b in zip(i[ok],j[ok]):
    ty,_=classify(v[F[a]],v[F[b]]);pair=tuple(sorted((int(a),int(b))))
    if ty=='degenerate':u.add(pair)
    elif ty!='separated':h.add(pair)
 ps=shared.pair_list(F,active[F].any(1));sh=shared.audit(v,F,ps);s={k for k in S0 if not np.isin(k,af).any()}|{tuple(t['pair'])for t in sh['witnesses']}
 return h,u,s
res={'scope':__doc__,'baselineSelf':[len(P0),len(S0)],'rows':[],'releaseReady':False}
def trial(group,ps,ring,bound,mode):
 global EPS
 act=np.zeros(n,bool);act[np.unique(F[np.array(ps).ravel()].ravel())]=True
 for _ in range(ring):act[edge[act[edge].any(1)].ravel()]=True
 act&=~fixed;free=np.flatnonzero(act);mp=np.full(n,-1,int);mp[free]=np.arange(len(free));nv=3*len(free);fi=np.flatnonzero(act[F].any(1));ei=np.flatnonzero(act[edge].any(1));rr=[];cc=[];vv=[];rhs=[]
 def add(ids,gr,lim,sl=-1):
  row=len(rhs);used=False
  for v,g in zip(ids,gr):
   t=mp[v]
   if t<0:continue
   for k,a in enumerate(g):
    if a:rr.append(row);cc.append(3*t+k);vv.append(float(a));used=True
  if used:
   rhs.append(float(lim))
   if sl>=0:rr.append(row);cc.append(2*nv+sl);vv.append(-1.)
 aaAll=F[ps[0][0]];bbAll=np.unique(F[[j for i,j in ps]].ravel());nn=np.concatenate([axes(Y[F[[a for a,b in ps]]],Y[F[[b for a,b in ps]]])[0].reshape(-1,3),axes(X[F[[a for a,b in ps]]],X[F[[b for a,b in ps]]])[0].reshape(-1,3)])
 commonAxis=max([u for u in nn if N(u)>.9],key=lambda u:(Y[aaAll]@u).min()-(Y[bbAll]@u).max());print('common gap',float((Y[aaAll]@commonAxis).min()-(Y[bbAll]@commonAxis).max()),flush=True)
 for i,(a,b) in enumerate(ps):
  aa=F[a];bb=F[b];d=commonAxis if mode=='common' else target_axis(aa,bb,mode);common=np.intersect1d(aa,bb)
  if len(common):
   o=common[0]
   for v in aa[~np.isin(aa,common)]:add([v,o],[-d,d],float((Y[v]-Y[o])@d)-.0004,i)
   for v in bb[~np.isin(bb,common)]:add([v,o],[d,-d],float((Y[o]-Y[v])@d)-.0004,i)
  else:
   for v in aa:
    for u in bb:add([v,u],[-d,d],float((Y[v]-Y[u])@d)-.0004,i)
 # All prospective separated nonadjacent self plus native lat pair guards.
 disp=2*np.sqrt(3)*bound+.0001;EPS=disp;T=Y[F];U=L[LF];guards=0
 for ii,jj in broad(T[fi],T):
  a=fi[ii];b=jj;ok=(a!=b)&~(F[a,:,None]==F[b,None,:]).any((1,2));a=a[ok];b=b[ok]
  ax,g=best_axis(T[a],T[b])
  for i,j,d,h in zip(a[g>1e-7],b[g>1e-7],ax[g>1e-7],g[g>1e-7]):
   if h>disp:continue
   va=F[i];vb=F[j];mid=((Y[va]@d).min()+(Y[vb]@d).max())*.5;margin=min(float(h)*.2,.0005)
   for u in va:add([u],[-d],max(0.,float(Y[u]@d-mid)-margin))
   for u in vb:add([u],[d],max(0.,float(mid-Y[u]@d)-margin))
   guards+=1
 for ii,jj in broad(T[fi],U):
  a=fi[ii];b=jj;ax,g=best_axis(T[a],U[b])
  for i,j,d,h in zip(a[g>1e-7],b[g>1e-7],ax[g>1e-7],g[g>1e-7]):
   if h>disp:continue
   lower=(U[j]@d).max()+min(float(h)*.4,.001)
   for u in F[i]:add([u],[-d],max(0.,float(Y[u]@d-lower)))
   guards+=1
 EPS=1e-7
 t=Y[F[fi]];cr=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);ar=N(cr)/Ae[fi];nn=cr/np.maximum(N(cr)[:,None],1e-30);gr=np.stack([np.cross(t[:,1]-t[:,2],nn),np.cross(t[:,2]-t[:,0],nn),np.cross(t[:,0]-t[:,1],nn)],1)/Ae[fi,None,None]
 for ids,d,x in zip(F[fi],gr,ar):add(ids,d,max(0,1.9999-x));add(ids,-d,max(0,x-.5001))
 e=edge[ei];ev=Y[e[:,1]]-Y[e[:,0]];er=N(ev)/Le[ei];eg=ev/(np.maximum(N(ev)[:,None],1e-30)*Le[ei,None])
 for ids,d,x in zip(e,eg,er):
  add(ids,np.stack([-d,d]),max(0,1.9999-x));add(ids,np.stack([d,-d]),max(0,x-.5001))
 for i in range(nv):
  for s in [1,-1]:rr.extend([len(rhs)]*2);cc.extend([i,nv+i]);vv.extend([s,-1]);rhs.append(0.)
 M=coo_matrix((vv,(rr,cc)),shape=(len(rhs),2*nv+len(ps))).tocsr();opt=linprog(np.r_[np.zeros(nv),np.full(nv,.1),np.full(len(ps),10000.)],A_ub=M,b_ub=np.asarray(rhs),bounds=[(-bound,bound)]*nv+[(0,None)]*nv+[(0,None)]*len(ps),method='highs',options={'time_limit':10})
 print('SOLVE',group,ring,bound,mode,nv,guards,opt.success,flush=True)
 if not opt.success:return
 best=None
 for amp in [1.,.75,.5,.25,.125]:
  z=Y.copy();z[free]+=amp*opt.x[:nv].reshape(-1,3);raw1=(z*S).astype('<f4');assert np.array_equal(raw1[fixed],raw[fixed]);z=raw1.astype(float)/S;me=metrics(z)
  if me['edgeBad']or me['faceBad']or not .95<=me['volume']<=1.05:continue
  h,u,sh=affected_self(z,act);row={'cluster':group,'ring':ring,'bound':bound,'mode':mode,'amp':amp,'guards':guards,'nonadjacent':len(h),'shared':len(sh),'addedNonadjacent':len(h-P0),'addedShared':len(sh-S0),'uncertain':len(u),'metrics':me,'maxMoveMm':float(N(z-Y).max())};res['rows'].append(row);print('TRIAL',row,flush=True)
  if not (h-P0 or sh-S0 or u) and len(h)+len(sh)<len(P0)+len(S0):
   best=(raw1,row);break
 if best:
  v,row=best;ix=np.flatnonzero((v!=Y0).any(1));li=p['index'][~I];val=p['position'][~I];qpath=D/f'serr-self2-{group}-{ring}-{bound}-{mode}0730.npz';np.savez_compressed(qpath,index=np.r_[li,ix+nlat].astype('<u4'),position=np.r_[val,v[ix]],latCount=nlat);row.update({'file':qpath.name,'sha':H(qpath.read_bytes())});print('CAND',row,flush=True)
 (D/'serratus-self2-local0730.json').write_text(json.dumps(res,indent=2))
for mode in ['common','sat','source']:
 for ring in [1,2]:
  for bound in [.025,.075,.15]:
   trial('remaining',pairs,ring,bound,mode)
