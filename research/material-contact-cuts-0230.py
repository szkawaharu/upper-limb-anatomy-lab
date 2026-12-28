"""Research: exact rounded adaptive cuts with collision support cohorts for material-guided scalar blending of original fan deformation
toward actual linear/contact field on the source geodesic neighborhoods of
the verified visible latissimus and pectoral-abdomen defects. No owner
movement, no pose-independent reclassification, exact rounded full shape,
sampled bone, self and mutual nonworsening before retaining any geometry."""
from pathlib import Path as P
import json,hashlib,base64,zlib
import numpy as np
from scipy.sparse import coo_matrix,csr_matrix,vstack
from scipy.sparse.csgraph import dijkstra
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
code=P('research/contact-context-0130.py').read_text();exec(compile(code[:code.index("for n,m in [('v58Levator'")],"exact 90 inputs","exec"))
# Source-relative SAT face IDs and bone helper reproduced from exact prior research.
bcode=P('research/ant-bonecut-contact-0130.py').read_text();start=bcode.index('class Bone:');end=bcode.index("target='v60DeltAnt'");exec(compile(bcode[start:end],'bone','exec'))
start=bcode.index('def broad(');end=bcode.index('allfaces=np.arange',start);exec(compile(bcode[start:end],'exact pair','exec'))
from linear_shared_feature import certify_shared
A=P('/tmp/upper-limb-atlas');W=P('test-results/v077-material-contact-cuts-0230');W.mkdir(parents=True,exist_ok=True)
M=P('test-results/v077-material-control-0230');rr=J(M/'receipt.json');assert rr['complete'];stage=next(x for x in rr['stage']if x['angle']==90);assert stage['bones']==pose['bones']
manifest=J(R/'v077-20261229-0200-visual-op-manifest.json');raw=zlib.decompress(base64.b64decode(''.join((R/p).read_text()for p in manifest['parts'])));assert H(raw)==manifest['payloadSha256'];pack=json.loads(raw);t0=next(f for f in pack['files']if f['name']=='visible-target-attribution.json');bb=zlib.decompress(base64.b64decode(t0['data']));assert H(bb)==t0['sha256'];targets={x['id']:np.asarray(x['faceIndices'],int)for x in json.loads(bb)['rows']}
bones={k:Bone(k,f,pose['bones'][k])for k,f in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
deficit=lambda a:np.maximum(.5-a,0)+np.maximum(a-2,0)
out={'scope':__doc__,'sourceArtifact':18059720821,'materialArtifact':18071089175,'materialReceiptSHA':H((M/'receipt.json').read_bytes()),'rows':[],'releaseReady':False}
for id in ['v60PecAbd','v59Lat']:
 X,F,Q,pin=stock[id];f=next(x for x in stage['rows']if x['id']==id)['files'];B0=(Q*s).astype('<f4')
 assert H(B0.tobytes())==f['stock']['sha']
 b=(M/f['linearContact']['name']).read_bytes();assert H(b)==f['linearContact']['sha'];LQ=np.frombuffer(b,'<f4').reshape(-1,3);assert np.array_equal(LQ[pin],B0[pin]);D=LQ.astype(float)/s-Q;D[pin]=0
 target=targets[id];core=np.unique(F[target]);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);LL=N(X[E[:,1]]-X[E[:,0]]);assert LL.min()>0
 graph=coo_matrix((np.tile(LL,2),(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X))).tocsr();dist=dijkstra(graph,directed=False,indices=core,min_only=True,limit=20)
 def vec(y):return np.cross(y[F[:,1]]-y[F[:,0]],y[F[:,2]]-y[F[:,0]])
 Ar=N(vec(X));assert Ar.min()>0
 a0=N(vec(Q))/Ar;e0=N(Q[E[:,1]]-Q[E[:,0]])/LL;da0=deficit(a0);de0=deficit(e0);baseDef=float(da0[target].sum())
 def shape(y):
  z=(y*s).astype('<f4');z[pin]=B0[pin];Y=z.astype(float)/s;a=N(vec(Y))/Ar;e=N(Y[E[:,1]]-Y[E[:,0]])/LL;da=deficit(a);de=deficit(e);n=vec(Y);n0=vec(Q);co=np.einsum('ij,ij->i',n,n0)/np.maximum(N(n)*N(n0),1e-20)
  r={'targetBad':int((da[target]>0).sum()),'targetDeficit':float(da[target].sum()),'areaBad':int((da>0).sum()),'edgeBad':int((de>0).sum()),'newArea':int(((da>0)&(da0==0)).sum()),'newEdge':int(((de>0)&(de0==0)).sum()),'worseArea':int((da>da0+1e-5).sum()),'worseEdge':int((de>de0+1e-5).sum()),'negativeNormals':int((co<=0).sum()),'minimumCos':float(co.min()),'moveMm':float(N(Y-Q).max()),'moved':int((z!=B0).any(1).sum()),'pinExact':bool(np.array_equal(z[pin],B0[pin]))}
  r['shapePass']=r['pinExact'] and not any(r[k]for k in ('newArea','newEdge','worseArea','worseEdge','negativeNormals'))
  return r,Y,z
 result={'id':id,'sourceHash':f['rest']['sha'],'linearContactHash':f['linearContact']['sha'],'baseTargetDeficit':baseDef,'targetFaces':len(target),'candidates':[],'accepted':[]}
 # Strong exact F32 taper test before LP. Bone checks only if shape passes.
 for radius in [4,8,16]:
  t=np.clip(1-dist/radius,0,1);t=t*t*(3-2*t);t[pin]=0
  for alpha in [.025,.05,.1,.25,.5,1.]:
   r,_,_=shape(Q+D*(alpha*t[:,None]));r.update(mode='taper',radius=radius,alpha=alpha);result['candidates'].append(r)
 print('TAPER',id,json.dumps(sorted(result['candidates'],key=lambda r:(r['newArea']+r['newEdge']+r['worseArea']+r['worseEdge'],r['targetDeficit']))[:4]),flush=True)
 for radius in [8.]:
  active=(dist<=radius)&~pin&(N(D)>1e-7);vi=np.flatnonzero(active);vm=np.full(len(X),-1,int);vm[vi]=np.arange(len(vi));nv=len(vi);fi=np.flatnonzero(active[F].any(1));ei=np.flatnonzero(active[E].any(1));FF=F[fi];EE=E[ei];AA=Ar[fi];EL=LL[ei]
  # Original vertex, all affected face-centroid, edge-midpoint samples and
  # target dense barycentric grid, not only screen point.
  sid=np.r_[np.tile(vi[:,None],(1,3)),FF,np.c_[EE,EE[:,0]]];sb=np.r_[np.tile([1.,0.,0.],(nv,1)),np.full((len(FF),3),1/3),np.tile([.5,.5,0.],(len(EE),1))]
  bary=np.asarray([[i/6,j/6,1-(i+j)/6]for i in range(7)for j in range(7-i)],float);sid=np.r_[sid,np.repeat(F[target],len(bary),axis=0)];sb=np.r_[sb,np.tile(bary,(len(target),1))]
  sample=lambda Y:(Y[sid]*sb[:,:,None]).sum(1);src=sample(X);bs=sample(Q);srcDist={k:np.maximum(-b.signed(src,False),0)for k,b in bones.items()};baseD={k:np.maximum(-b.signed(bs),0)-srcDist[k]for k,b in bones.items()}
  def mat(ind,g):
   i=[];j=[];v=[]
   for k in range(ind.shape[1]):
    ix=vm[ind[:,k]];ok=ix>=0;i.extend(np.flatnonzero(ok));j.extend(ix[ok]);v.extend(np.einsum('ij,ij->i',g[ok,k],D[ind[ok,k]]))
   return coo_matrix((v,(i,j)),shape=(len(ind),nv)).tocsr()
  I=[];J0=[];V=[]
  for k in range(2):
   ix=vm[EE[:,k]];ok=ix>=0;I.extend(np.flatnonzero(ok));J0.extend(ix[ok]);V.extend(np.full(ok.sum(),1 if k else -1))
  G=coo_matrix((V,(I,J0)),shape=(len(EE),nv)).tocsr();edgeBound=.025*EL
  print('SCALAR_REGION',id,radius,nv,len(fi),len(ei),len(sid),flush=True)
  cuts=[];locked=set()
  def solve(y,beta,trust):
   tri=y[FF];u=tri[:,1]-tri[:,0];v=tri[:,2]-tri[:,0];cr=np.cross(u,v);n=N(cr);nr=cr/np.maximum(n[:,None],1e-20);rat=n/AA;g1=np.cross(v,nr)/AA[:,None];g2=np.cross(nr,u)/AA[:,None];MA=mat(FF,np.stack([-g1-g2,g1,g2],1))
   d=y[EE[:,1]]-y[EE[:,0]];ln=N(d);er=ln/EL;dr=d/np.maximum(ln[:,None],1e-20)/EL[:,None];ME=mat(EE,np.stack([-dr,dr],1))
   au=np.maximum(1.9999,a0[fi]);al=np.minimum(.5001,a0[fi]);eu=np.maximum(1.9999,e0[ei]);el=np.minimum(.5001,e0[ei])
   G0=[MA,-MA,ME,-ME,G,-G];br=[au-rat,rat-al,eu-er,er-el,edgeBound-G@beta,edgeBound+G@beta]
   pts=sample(y)
   for k,b in bones.items():
    sd=b.signed(pts,margin=1.);allow=srcDist[k]+np.maximum(.095,baseD[k]);sel=np.flatnonzero(sd+allow<max(.35,3*trust))
    if len(sel):
     grad=b.grad(pts[sel]);G0.append(-mat(sid[sel],grad[:,None,:]*sb[sel,:,None]));br.append(sd[sel]+allow[sel])
   for cut,rhs in cuts:G0.append(cut);br.append(rhs-cut@beta)
   sel=np.isin(fi,target);sg=(rat>2).astype(float)-(rat<.5).astype(float);c=np.asarray(MA[sel].T@sg[sel]).ravel()+.0001
   bound=np.minimum(trust/np.maximum(N(D[vi]),1e-9),.25)
   return linprog(c,A_ub=vstack(G0,format='csr'),b_ub=np.concatenate(br),bounds=[(0.,0.) if i in locked else z for i,z in enumerate(zip(np.maximum(-beta,-bound),np.minimum(1-beta,bound)))],method='highs',options={'time_limit':35})
  def bonecheck(y):
   p=sample(y);r={}
   for k,b in bones.items():
    d=np.maximum(-b.signed(p),0)-srcDist[k];r[k]={'new':int(((d>.1)&(baseD[k]<=.1)).sum()),'worse':int((d>np.maximum(.1,baseD[k])+1e-6).sum()),'max':float(d.max(initial=0))}
   return r
  def static_guard(Y,changed):
   faceids=np.flatnonzero(changed[F].any(1));bh,bu=hits(Q,F,Q,F,faceids,True);hh,hu=hits(Y,F,Y,F,faceids,True)
   r={'selfNew':len(hh-bh),'selfUnknownNew':len((hu-hh)-(bu-bh)),'sharedNew':0,'other':{}};block=set();selfpairs=(hh-bh)|((hu-hh)-(bu-bh))
   for i,j in selfpairs:block.update(map(int,F[[i,j]].ravel()))
   # All incident shared-feature pairs on original source topology.
   lookup={}
   for f0,tri in enumerate(F):
    for v in tri:lookup.setdefault(int(v),[]).append(f0)
   pairs=sorted({tuple(sorted((int(i),int(j))))for i in faceids for v in F[i] for j in lookup[int(v)]if i!=j})
   for n in (1,2):
    pp=[(i,j)for i,j in pairs if len(set(F[i])&set(F[j]))==n]
    if not pp:continue
    S0=[];U=[];V=[]
    for i,j in pp:
     a=set(map(int,F[i]));b=set(map(int,F[j]));S0.append(sorted(a&b));U.append(sorted(a-b));V.append(sorted(b-a))
    S0=np.asarray(S0);U=np.asarray(U);V=np.asarray(V);a0s=set();a1s=set()
    for st in range(0,len(pp),4096):
     s0=S0[st:st+4096];u=U[st:st+4096];v=V[st:st+4096];a,_=certify_shared(Q,Q,s0,u,v,max_depth=0);b,_=certify_shared(Y,Y,s0,u,v,max_depth=0);a0s.update(st+x for x in a);a1s.update(st+x for x in b)
    r['sharedNew']+=len(a1s-a0s)
    for idx in a1s-a0s:block.update(map(int,F[list(pp[idx])].ravel()))
   for k,(x,g,q,c)in regs.items():
    if k==id:continue
    a,au=hits(Q,F,q,g,faceids);b,bu0=hits(Y,F,q,g,faceids);r['other'][k]={'new':len(b-a),'newUnknown':len((bu0-b)-(au-a))}
    for i,j in (b-a)|((bu0-b)-(au-a)):block.update(map(int,F[i]))
   r['passed']=not(r['selfNew']or r['selfUnknownNew']or r['sharedNew']or any(x['new']or x['newUnknown']for x in r['other'].values()));r['collisionTrialDofs']=sorted(set(int(vm[v])for v in block if vm[v]>=0));return r
  # Adaptive cuts from exact rounded candidate surface: linearize the
  # actual offending area/edge at the candidate, not only the original pose.
  # If the residual repeats, freeze only affected free scalar trial DOFs;
  # never redefine anatomical ownership or relax any shape/contact gate.
  beta=np.zeros(nv);y=Q.copy();best=None
  def shapeCuts(Y,bv):
   a=N(vec(Y))/Ar;e=N(Y[E[:,1]]-Y[E[:,0]])/LL;da=deficit(a);de=deficit(e);badA=np.flatnonzero(((da>0)&(da0==0))|(da>da0+1e-5));badE=np.flatnonzero(((de>0)&(de0==0))|(de>de0+1e-5));cohort=set()
   for kind,ids in [('area',badA),('edge',badE)]:
    if not len(ids):continue
    if kind=='area':
     ff=F[ids];tri=Y[ff];u=tri[:,1]-tri[:,0];v=tri[:,2]-tri[:,0];cr=np.cross(u,v);n=N(cr);nr=cr/np.maximum(n[:,None],1e-20);rat=n/Ar[ids];g1=np.cross(v,nr)/Ar[ids,None];g2=np.cross(nr,u)/Ar[ids,None];dd=mat(ff,np.stack([-g1-g2,g1,g2],1));old=a0[ids]
    else:
     ff=E[ids];d=Y[ff[:,1]]-Y[ff[:,0]];ln=N(d);rat=ln/LL[ids];g=d/np.maximum(ln[:,None],1e-20)/LL[ids,None];dd=mat(ff,np.stack([-g,g],1));old=e0[ids]
    up=rat>2;sign=np.where(up,1.,-1.);bound=np.where(up,np.maximum(1.9999,old),np.minimum(.5001,old));row=dd.multiply(sign[:,None]).tocsr();rhs=sign*(bound-rat)+row@bv-1e-6
    # Ignore empty rows only if they imply no movement can affect them;
    # record and stop instead of relaxing a constraint.
    if np.any(np.diff(row.indptr)==0):raise RuntimeError('empty offending derivative')
    cuts.append((row,rhs));cohort.update(int(i)for i in vm[ff].ravel()if i>=0)
   return cohort,len(badA),len(badE)
  def boneCuts(Y,bv):
   pts=sample(Y);cohort=set();num=0
   for k,b in bones.items():
    sd=b.signed(pts,margin=1.);allow=srcDist[k]+np.maximum(.1,baseD[k]);z=-sd-allow;sel=np.flatnonzero(z>1e-6)
    if not len(sel):continue
    grad=b.grad(pts[sel]);row=-mat(sid[sel],grad[:,None,:]*sb[sel,:,None]);rhs=-z[sel]+row@bv-1e-6;cuts.append((row,rhs));cohort.update(int(i)for i in vm[sid[sel]].ravel()if i>=0);num+=len(sel)
   return cohort,num
  history=[]
  contactRounds=0
  for it in range(1,25):
   ans=solve(y,beta,.15)
   if not ans.success:
    result['candidates'].append(dict(mode='scalarCuts',radius=radius,iteration=it,status=ans.message,locked=len(locked),cuts=len(cuts))); 
    # Reset only failed added cuts; lock the union of the implicated free
    # trial coefficients. The old all-zero feasible state remains unchanged.
    if history and history[-1]:
     locked.update(history[-1]);cuts=[];continue
    break
   bv=.25*ans.x;Y=Q.copy();Y[vi]+=D[vi]*bv[:,None];r,YY,z=shape(Y);r.update(mode='scalarCuts',radius=radius,iteration=it,alpha=.25,betaMax=float(bv.max(initial=0)),solver=ans.message,locked=len(locked),cuts=len(cuts));result['candidates'].append(r)
   # A cut is in absolute beta coordinates; scaling the LP solution
   # can break a cut, so compare full candidate as well after first round.
   if it>1:
    bv=ans.x;Y=Q.copy();Y[vi]+=D[vi]*bv[:,None];r,YY,z=shape(Y);r.update(mode='scalarCuts',radius=radius,iteration=it,alpha=1.,betaMax=float(bv.max(initial=0)),solver=ans.message,locked=len(locked),cuts=len(cuts));result['candidates'].append(r)
   if r['shapePass'] and r['targetDeficit']<baseDef-1e-5:
    r['bone']=bonecheck(YY)
    if not any(a['new']or a['worse']for a in r['bone'].values()):
     r['static']=static_guard(YY,(z!=B0).any(1));print('CUT_EXACT_SHAPE_BONE_CONTACT',id,it,json.dumps(r,separators=(',',':')),flush=True)
     if r['static']['passed']:
      best=(r,bv,YY,z);break
     contactRounds+=1;cohort=set(r['static']['collisionTrialDofs'])-locked
     if contactRounds>=3 or not cohort:break
     # Free trial DOFs only, never reclassify source owners. Re-solve
     # using original field and original exact guards with collision-support
     # coefficients held at zero. No failing coordinates reused.
     locked.update(cohort);cuts=[];history=[];continue
    cohort,num=boneCuts(YY,bv);history.append(cohort);print('CUT_BONE',id,it,num,len(cohort),flush=True)
   else:
    if r['moved']==0 or r['targetDeficit']>=baseDef-1e-5:break
    cohort,na,ne=shapeCuts(YY,bv);history.append(cohort);print('CUT_SHAPE',id,it,na,ne,len(cohort),r['targetDeficit'],flush=True)
   if len(history)>=3 and history[-1] and history[-1]==history[-2]==history[-3]:
    locked.update(history[-1]);cuts=[]
  if best:
   r,beta,y,z=best;r['retained']=r['static']['passed']
   if r['retained']:
    name=f'{id}-{radius:g}-exact.f32';(W/name).write_bytes(z.tobytes());r['file']=name;r['sha']=H(z.tobytes());result['accepted'].append(r)
   print('SCALAR_CUTS_BEST',id,radius,json.dumps(r,separators=(',',':')),flush=True)
  else:print('SCALAR_CUTS_NO_PASS',id,radius,json.dumps(sorted([q for q in result['candidates']if q.get('radius')==radius and q.get('mode')=='scalarCuts' and 'targetDeficit'in q],key=lambda r:(r['newArea']+r['newEdge']+r['worseArea']+r['worseEdge'],r['targetDeficit']))[:3]),flush=True)
 out['rows'].append(result);(W/'receipt.json').write_text(json.dumps(out,indent=2))
out['complete']=len(out['rows'])==2;(W/'receipt.json').write_text(json.dumps(out,indent=2));print('MATERIAL_CONTACT_CUTS_COMPLETE',[(x['id'],len(x['accepted']))for x in out['rows']],flush=True)
