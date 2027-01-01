"""Independent stock-native posterior deltoid local shape feasibility diagnostic.
Keep exact existing fixed source weights/positions and all exterior vertices.
Use source-frame direction only, not a new attachment or forced bone cover.
Per-edge/area adverse gates no worse than unchanged baseline, all 82 bones
and 16 stock muscles plus exact upper/middle reference guards. Numerical
proposal only; exact triangle audits and native visual comparison separate.
This coarse stock mesh is NOT the protected raw material source."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,sys,itertools,importlib.util,re,time
from scipy.sparse import coo_matrix,csr_matrix,vstack,hstack,eye
from scipy.optimize import linprog
from scipy.spatial import cKDTree
from scipy.spatial.transform import Rotation
P=Path('/tmp/stock-midpoint0030');C=Path('../grid1030');R=Path('research/20270101-1030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();tag=sys.argv[1];trust=float(sys.argv[2]);radius=float(sys.argv[3]);start=time.time()
sr=json.load(open(P/'receipt.json'));ref=json.load(gzip.open('research/20270101-0030/stock-midpoint-receipt0030.json.gz'));assert sr==ref and sr['allPassed'];pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];k='v60DeltPost';rec=next(x for x in sr['source']if x['id']==k)
def read(q,p,t,d=3):
 b=(p/q['name']).read_bytes();assert H(b)==q['sha'];return np.frombuffer(b,t).reshape(-1,d)
X=read(rec['files']['rest'],P/'reference','<f4').astype('f8')/S;F=read(rec['files']['faces'],P/'reference','<u4');V=read(pose['files'][k],P,'<f4').astype('f8')/S;w=read(rec['files']['weights'],P/'reference','<f4',1).ravel()
rg=rig['scapula'];sc=Rotation.from_quat(rg['q']).apply(X-np.array(rg['rest'])/S)+np.array(rg['p'])/S;delta=sc-V;fixed=(w==0)|(w==1);delta[fixed]=0
q=json.load(gzip.open(R/'deltoid-rim-witness1030.json.gz'));g=[x for x in q if x['muscle']==k and x['bone']=='scapula'and abs(x['sourceSignedMm'])<=1 and x['actualSignedMm']>2 and x['actualSignedMm']-x['sourceSignedMm']>1 and not x['uncertain']];assert len(g)==161
src=np.array([x['sourceMm']for x in g]);ss=np.array([x['stockFace']for x in g]);bary=np.array([x['bary']for x in g]);base=np.einsum('ij,ijk->ik',bary,V[F[ss]]);rigid=np.einsum('ij,ijk->ik',bary,sc[F[ss]]);dist=cKDTree(src).query(X)[0]
active=np.flatnonzero((dist<radius)&(w<.23)&~fixed);loc=np.full(len(X),-1,int);loc[active]=np.arange(len(active));nv=len(active)*3;mark=loc>=0;aff=np.flatnonzero(mark[F].any(1));pts=np.unique(F[aff]);E=np.unique(np.sort(F[aff][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);N=lambda x:np.linalg.norm(x,axis=-1)
print('source local',len(active),'vertices',len(aff),'faces',len(E),'edges',flush=True)
obj=np.zeros_like(X)
for i,t in enumerate(F[ss]):
 d=rigid[i]-base[i];d=d/max(N(d),1e-12);np.add.at(obj,t,bary[i,:,None]*d)
v=obj[active].ravel();v/=max(abs(v).max(initial=0),1e-12)
rows=[];cols=[];vals=[];rhs=[]
def cut(ids,grad,bound):
 ix=loc[ids];sel=ix>=0
 if not sel.any():return
 j=(ix[sel,None]*3+np.arange(3)).ravel();c=grad[sel].ravel();keep=abs(c)>1e-14
 if not keep.any():return
 if bound is None:return
 assert bound>=-1e-7, float(bound)
 rows.extend([len(rhs)]*int(keep.sum()));cols.extend(j[keep].tolist());vals.extend(c[keep].tolist());rhs.append(float(max(0,bound)))
def combo(ids,weights,vec,bound):cut(ids,weights[:,None]*vec[None,:],bound)
# Direct stock source edge/area constraints; preserve existing adverse ratios without allowing new ones.
edge0=N(X[E[:,1]]-X[E[:,0]]);edgeBase=N(V[E[:,1]]-V[E[:,0]])/edge0
T=F[aff];A0=N(np.cross(X[T[:,1]]-X[T[:,0]],X[T[:,2]]-X[T[:,0]]));assert(edge0>0).all()and(A0>0).all()
def evalshape(Y):
 e=Y[E[:,1]]-Y[E[:,0]];L=N(e);assert (L>0).all()
 A=Y[T];u=A[:,1]-A[:,0];v0=A[:,2]-A[:,0];cr=np.cross(u,v0);ar=N(cr);nn=cr/np.maximum(ar[:,None],1e-30);gb=np.cross(v0,nn);gc=np.cross(nn,u);ag=np.stack([-gb-gc,gb,gc],axis=1)/A0[:,None,None];eg=np.stack([-e/L[:,None],e/L[:,None]],axis=1)/edge0[:,None,None]
 return L/edge0,ar/A0,eg,ag
eb,ab,eg,ag=evalshape(V);elo=np.minimum(.5,eb);ehi=np.maximum(2,eb);alo=np.minimum(.5,ab);ahi=np.maximum(2,ab)
temporaryLock=set()
def shape_cuts(Y,trial=False):
 e,a,G,A=evalshape(Y);old=Y-V;n=0
 for data,g0,IDs,lo,hi in [(e,G,E,elo,ehi),(a,A,T,alo,ahi)]:
  for sign,limit in [(1,hi),(-1,-lo)]:
   slack=limit-sign*data;idx=np.flatnonzero(slack < (-1e-7 if trial else trust*np.abs(g0).sum((1,2))+1e-9))
   for i in idx:
    gr=sign*g0[i];b=slack[i]+float((gr*old[IDs[i]]).sum())
    if b>=-1e-9:cut(IDs[i],gr,b);n+=1
    elif trial and slack[i]<-1e-7:
     # A nonlinear correction tangent which excludes the accepted zero
     # move is NOT used. Freeze its affected free vertices temporarily
     # in this independent diagnostic to keep original shape exact.
     for vertex in IDs[i]:
      if loc[vertex]<0 or int(vertex) in temporaryLock:continue
      temporaryLock.add(int(vertex))
      for ax in np.eye(3):
       combo(np.array([vertex]),np.ones(1),ax,0);combo(np.array([vertex]),np.ones(1),-ax,0)
      n+=6
 return n
shape_cuts(V)
# Neighbor displacement variation constrained in rest units, no new support seam.
for j,(a,b) in enumerate(E):
 d=min(trust*.65,.08+.45*edge0[j])
 for ax in np.eye(3):
  combo(np.array([a,b]),np.array([1.,-1.]),ax,d);combo(np.array([a,b]),np.array([-1.,1.]),ax,d)
# All changed-surface vertices, edge midpoints, triangle centroids.
I=np.r_[np.repeat(pts[:,None],3,axis=1),np.c_[E,E[:,1]],F[aff]]
W=np.r_[np.tile([1.,0,0],(len(pts),1)),np.tile([.5,.5,0],(len(E),1)),np.tile([1/3]*3,(len(aff),1))]
Xc=np.einsum('ij,ijk->ik',W,X[I]);Vc=np.einsum('ij,ijk->ik',W,V[I]);nearBound=np.sqrt(3)*trust+1e-8;bounds=[Vc.min(0)-nearBound,Vc.max(0)+nearBound]
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd);checks=[];forward=[];recip=[]
def guard(name,rest,faces,actual,rot=None,bp=None,br=None,bone=False):
 inv=lambda X:rot.inv().apply(X-bp)+br if rot is not None else X
 q0=inv(Vc);MV=rest if bone else actual;sel=np.flatnonzero(((q0>=MV.min(0)-nearBound)&(q0<=MV.max(0)+nearBound)).all(1));before=len(rhs)
 if len(sel):
  with nd.Mesh(MV,faces)as M:d0,fi,bc,fl,_=M.query(q0[sel],threads=3)
  if bone:
   with nd.Mesh(rest,faces)as M:ds,_,_,sf,_=M.query(Xc[sel],threads=3)
   reserve=np.maximum(-ds,0);unc=((sf!=0)&(abs(ds)>1e-6))|((fl!=0)&(abs(d0)>1e-6));limit=.1;lo=np.minimum(d0,-reserve-.085)
  else:reserve=np.zeros(len(sel));unc=(fl!=0)&(abs(d0)>1e-6);limit=.005;lo=np.minimum(d0,-.004)
  rel=q0[sel]-np.einsum('ij,ijk->ik',bc,MV[faces[fi]]);norm=N(rel);grad=rel/np.maximum(norm[:,None],1e-30)*np.sign(d0)[:,None];grad=rot.apply(grad)if bone else grad
  slack=d0-lo
  for j in np.flatnonzero((slack<nearBound)|unc):
   i=sel[j]
   if unc[j]or norm[j]<1e-10:
    for ax in np.eye(3):combo(I[i],W[i],ax,0);combo(I[i],W[i],-ax,0)
   else:combo(I[i],W[i],-grad[j],slack[j])
  forward.append((name,MV,faces,rot,bp,br,sel,reserve,d0,unc,limit,bone))
 checks.append(dict(mesh=name,direction='forward',samples=len(sel),rows=len(rhs)-before))
 # Reciprocal local envelope samples: preserve distance to prior nearest
 # point using an actual linear enclosing ball when already within tissue.
 pick=np.flatnonzero(((actual[faces].min(1)<=bounds[1])&(actual[faces].max(1)>=bounds[0])).all(1))
 if not len(pick):return
 ff=faces[pick];ii=np.unique(ff);ee=np.unique(np.sort(ff[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);Q0=np.vstack([actual[ii],actual[ee].mean(1),actual[ff].mean(1)]);Q0=Q0[((Q0>=bounds[0])&(Q0<=bounds[1])).all(1)]
 if not len(Q0):return
 with nd.Mesh(V,F)as M:bd,bfi,bb,bfl,_=M.query(Q0,threads=3)
 keep=((bd<0)|(abs(bd)<=.005))&(bfl==0)&mark[F[bfi]].any(1);bc0=np.einsum('ij,ijk->ik',bb,V[F[bfi]]);before=len(rhs)
 for i in np.flatnonzero(keep):
  rv=Q0[i]-bc0[i];rad=max(abs(float(bd[i])),.005);sl=rad*rad-float(rv@rv)
  if sl<-1e-7:continue
  for sign in itertools.product([-1.,1.],repeat=3):combo(F[bfi[i]],bb[i],-2*rv+trust*np.array(sign),sl)
 recip.append((name,Q0,bd,bfl));checks.append(dict(mesh=name,direction='reciprocal',samples=len(Q0),rows=len(rhs)-before))
 print(name,len(sel),len(Q0),len(rhs),flush=True)
atlas={a['id']:a for a in json.load(gzip.open('research/20261231-0300/atlas-receipt0300.json.gz'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bones={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bones.update({a['id']:a['file']for a in mm});assert len(bones)==82
for name,fn in bones.items():
 b=(Path('/tmp/atlas0530')/fn).read_bytes();assert H(b)==atlas[Path(fn).stem]['sha256'];n=int.from_bytes(b[80:84],'little');dt=np.dtype([('n','<f4',(3,)),('v','<f4',(3,3)),('attr','<u2')]);v0=np.frombuffer(b,dtype=dt,offset=84,count=n)['v'].astype(float).reshape(-1,3);u,J=np.unique(v0,axis=0,return_inverse=True);J=J.reshape(-1,3).astype('<u4');B=np.c_[-(u[:,0]+14),1.70/S+u[:,2]-1341,u[:,1]+72+.08/S]
 r=rig.get(name);rot=Rotation.from_quat(r['q'])if r else Rotation.identity();bp=np.array(r['p'])/S if r else np.zeros(3);br=np.array(r['rest'])/S if r else np.zeros(3);A=rot.apply(B-br)+bp
 if np.any(A.min(0)>bounds[1])or np.any(A.max(0)<bounds[0]):continue
 guard(name,B,J,A,rot,bp,br,True)
for r in sr['source']:
 name=r['id']
 if name==k:continue
 Z=read(pose['files'][name],P,'<f4').astype('f8')/S;FF=read(r['files']['faces'],P/'reference','<u4')
 if np.any(Z.min(0)>bounds[1])or np.any(Z.max(0)<bounds[0]):continue
 guard(name,None,FF,Z)
mp=C/'middle-ci/payload';m=json.load(open(mp/'manifest.json'));assert m==json.load(open('research/20270101-1000/middle-shoulder-payload-manifest1000.json'))
for r in [x for x in m['rows']if (x['kind'],x['mode']) in [('v59TrapUpper','lip100135'),('v59TrapMiddle','raw135')]]:
 def rd(k,h,t):b=(mp/r[k]).read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,3)
 Z=rd('hi','highSHA','<f4').astype('f8')+rd('lo','lowSHA','<f4').astype('f8');assert H(Z.tobytes())==r['decodedSHA'];Z/=S;FF=rd('f','facesSHA','<u4')
 if np.any(Z.min(0)>bounds[1])or np.any(Z.max(0)<bounds[0]):continue
 guard(r['kind']+'-candidate',None,FF,Z)
print('all guards',len(rhs),flush=True)
HIST=[];D=np.zeros_like(V);fit=None
for it in range(14):
 A=coo_matrix((vals,(rows,cols)),shape=(len(rhs),nv)).tocsr();B=np.array(rhs);I0=eye(nv,format='csr');Z=csr_matrix((A.shape[0],nv));mat=vstack([hstack([A,Z]),hstack([I0,-I0]),hstack([-I0,-I0])],format='csr')
 ans=linprog(np.r_[-v,np.full(nv,.005)],A_ub=mat,b_ub=np.r_[B,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv,method='highs-ipm',options={'time_limit':60,'primal_feasibility_tolerance':1e-8,'dual_feasibility_tolerance':1e-8})
 if not ans.success:print(ans.message,flush=True);break
 D[active]=ans.x[:nv].reshape(-1,3);Y=V+D;new=shape_cuts(Y,True);e,a,_,_=evalshape(Y);viol=int(((e<elo-1e-7)|(e>ehi+1e-7)).sum()+((a<alo-1e-7)|(a>ahi+1e-7)).sum());HIST.append(dict(iteration=it,rows=A.shape[0],newCuts=new,shapeViolators=viol,temporaryLocks=len(temporaryLock)));print(HIST[-1],flush=True);fit=ans
 if not new or not viol:break
results=[];accepted=False
if fit is not None:
 for alpha in [1,.75,.5,.25,.125,.0625,.03125]:
  Y=V+alpha*D;e,a,_,_=evalshape(Y);viol=int(((e<elo-1e-6)|(e>ehi+1e-6)).sum()+((a<alo-1e-6)|(a>ahi+1e-6)).sum())
  p=np.einsum('ij,ijk->ik',bary,Y[F[ss]]);progress=float(np.mean(N(base-rigid)-N(p-rigid)));result=dict(alpha=alpha,shapeViolations=viol,meanSelectedTowardSourceFrameMm=progress,maxShiftMm=float(N(alpha*D).max()),checks=[]);results.append(result)
  if viol or progress<=1e-4:print(result,flush=True);continue
  Y0=np.einsum('ij,ijk->ik',W,Y[I])
  for name,MV,faces,rot,bp,br,sel,reserve,d0,unc0,limit,bone in forward:
   q0=rot.inv().apply(Y0[sel]-bp)+br if bone else Y0[sel]
   with nd.Mesh(MV,faces)as M:d1,_,_,fl1,_=M.query(q0,threads=3)
   unc=(fl1!=0)&(abs(d1)>1e-6);depth0=np.maximum(-d0,0)-reserve;depth1=np.maximum(-d1,0)-reserve
   result['checks'].append(dict(mesh=name,direction='forward',newOrWorsened=int((depth1>np.maximum(depth0,limit)+1e-6).sum()),newUncertainty=int((unc&~unc0).sum())))
  with nd.Mesh(Y,F)as M:
   for name,Q0,d0,fl0 in recip:
    d1,_,_,fl1,_=M.query(Q0,threads=3);depth0=np.maximum(-d0,0);depth1=np.maximum(-d1,0)
    result['checks'].append(dict(mesh=name,direction='reciprocal',newOrWorsened=int((depth1>np.maximum(depth0,.005)+1e-6).sum()),newUncertainty=int(((fl1!=0)&(abs(d1)>1e-6)&~((fl0!=0)&(abs(d0)>1e-6))).sum())))
  print(result,flush=True)
  if all(not(x['newOrWorsened']or x['newUncertainty'])for x in result['checks']):
   assert np.array_equal(Y[fixed],V[fixed]);out=C/'posterior-source-frame';out.mkdir(exist_ok=True);Y.astype('<f8').tofile(out/(tag+'.mm.f64'));accepted=True;break
q=dict(scope=__doc__,tag=tag,trust=trust,radius=radius,activeVertices=len(active),affectedFaces=len(aff),edges=len(E),sourceOwnerCount=int(fixed.sum()),sourceGuideCount=len(g),contactGuardRows=checks,temporaryFeedbackLockedVertices=sorted(temporaryLock),history=HIST,trials=results,acceptedNumericalProposal=accepted,releaseReady=False)
(R/(tag+'-lp.json')).write_text(json.dumps(q,indent=2));print('RESULT',accepted,'seconds',time.time()-start,flush=True)
