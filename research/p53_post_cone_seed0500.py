"""Strict source-relative p53 posterior-deltoid local scalar transport.
Only moves free vertices in a narrow cone toward the alternative bone-anchored linear field;
preserves source faces and fixed points. Joint area/edge and sampled moving
bone non-worsening, exact Float32 re-evaluation; no clinical or release claims."""
from pathlib import Path as P
import vtk,time,sys
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from scipy.optimize import linprog
from scipy.sparse import coo_matrix,vstack,hstack,csr_matrix
# Reuse exactly our already executed source/rig and geometry helpers.
base=P('recovery1229-0430/p53_post_blend0430.py').read_text();exec(compile(base[:base.index('results=[]')],'verified helper definitions','exec'))
OUT=Path('recovery1229-0500/p53-cone-seed');OUT.mkdir(exist_ok=True);AT=Path('user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas')
class Bone:
 def __init__(self,id,file,rig):
  reader=vtk.vtkSTLReader();reader.SetFileName(str(AT/file));reader.Update();poly=vtk.vtkPolyData();poly.DeepCopy(reader.GetOutput());xyz=vtk_to_numpy(poly.GetPoints().GetData()).astype(float);v=np.c_[-(xyz[:,0]+14),1.70/s+xyz[:,2]-1341,xyz[:,1]+72+.08/s];pts=vtk.vtkPoints();pts.SetData(numpy_to_vtk(v,deep=True));poly.SetPoints(pts)
  self.poly=poly;self.d=vtk.vtkImplicitPolyDataDistance();self.d.SetInput(poly);self.id=id;self.rot=Rotation.from_quat(rig['q']);self.p=np.array(rig['p'])/s;self.rest=np.array(rig['rest'])/s;self.lo=v.min(0);self.hi=v.max(0)
 def back(self,z):return self.rot.inv().apply(z-self.p)+self.rest
 def signed(self,z,pose=True,margin=0):
  z=self.back(z)if pose else z;d=N(np.maximum(np.maximum(self.lo-z,z-self.hi),0));ix=np.flatnonzero(d<=margin)
  for i in ix:d[i]=self.d.EvaluateFunction(z[i])
  return d
 def grad(self,z):
  y=self.back(z);g=np.zeros((len(z),3))
  for i,p in enumerate(y):v=[0.,0.,0.];self.d.EvaluateGradient(p,v);g[i]=v
  return self.rot.apply(g)
def mat(idx,coef,rhs,n):
 m=np.asarray(idx);a=np.asarray(coef);r=np.asarray(rhs);assert m.shape==a.shape and m.ndim==2 and len(r)==len(m)
 ok=m>=0;rr=np.broadcast_to(np.arange(len(m))[:,None],m.shape)[ok]
 return coo_matrix((a[ok],(rr,m[ok])),shape=(len(m),n)).tocsr(),r
results=[]
for e in [93,101]:
 pose=next(a for a in R['source'] if a['elev']==e);meta=pose['meta'];id='v60DeltPost';r=next(a for a in pose['rows'] if a['id']==id);at=next(a for a in A['rows'] if a['elev']==e and a['id']==id)
 xu=read(r,'rest','<f4').reshape(-1,3).astype(float);yu=read(r,'positions','<f4').reshape(-1,3).astype(float);F=read(r,'faces','<u4').reshape(-1,3).astype(int);w=read(r,'weights','<f4').astype(float);pin=(w==0)|(w==1);a=meta['bones']['scapula'];b=meta['bones']['humerus']
 X=xu/s;Y=yu/s;lin=((1-w[:,None])*rigid(xu,a)+w[:,None]*rigid(xu,b));V=contact(xu,lin,w,b)/s;D=V-Y;D[pin]=0;assert N((lin-yu)[pin]).max()/s<.0001
 lengthD=N(D);unit=D/np.maximum(lengthD[:,None],1e-20);axis=np.eye(3)[np.argmin(np.abs(unit),axis=1)];orth1=np.cross(unit,axis);orth1/=np.maximum(N(orth1)[:,None],1e-20);orth2=np.cross(unit,orth1);M=np.stack([unit,orth1,orth2],axis=2)
 F0=N(area(X,F));E=edges(F);L=N(X[E[:,1]]-X[E[:,0]]);ar=areaR(Y,F,F0);er=edgeR(Y,E,L);EA=excess(ar);EE=excess(er);n0=area(Y,F)
 FF=np.array(at['outer']['faceIndices']);VF=np.array(at['visible']['faceIndices']);target=np.unique(F[FF[(ar[FF]<.5)|(ar[FF]>2)]]);assert not pin[target].any()
 G=coo_matrix((np.r_[L,L],(np.r_[E[:,0],E[:,1]],np.r_[E[:,1],E[:,0]])),shape=(len(X),len(X))).tocsr()
 bones={k:Bone(k,f,meta['bones'][k])for k,f in [('scapula','FMA13395.stl'),('humerus','FMA23130.stl'),('clavicle','FMA13322.stl')]}
 cam=meta['camera'];Q=np.array(meta['pv']).reshape(4,4);tv=np.unique(F[FF]);Yp=proj(Y*s,Q,cam['w'],cam['h']);beforeExtent=float(Yp[tv,0].min());tip=tv[Yp[tv,0]<=beforeExtent+max(2,.008*cam['h'])];xaxis=np.array([np.cos(cam['yaw']),0.,-np.sin(cam['yaw'])])
 seedPath=Path('recovery1229-0500/p53-tip-lp/93-r24-m2.f32' if e==93 else 'recovery1229-0500/p53-tip-lp3/101-r24-m2.f32')
 seed=np.frombuffer(seedPath.read_bytes(),'<f4').reshape(-1,3).astype(float)/s;changedSeed=np.flatnonzero((seed!=Y).any(1))
 target=np.union1d(changedSeed,tip[(~pin[tip])&(Yp[tip,0]<=beforeExtent+2.0)]);dist=dijkstra(G,indices=target,min_only=True)
 # Exact source-relative separating axes for the previously discovered new self pairs.
 ns={};pr=Path('user-review-1222/2230/original-guards/linear_swept_separation.py');exec(compile(pr.read_text().replace('from rtree.index import Index,Property',''),str(pr),'exec'),ns)
 failed=json.loads(Path('recovery1229-0430/p53-lp/pair-screen.json').read_text());prior=set();shared=set()
 failed['rows']+=json.loads(Path('recovery1229-0430/p53-lp2/pair-screen.json').read_text())['rows']
 for z in failed['rows']:
  if z['elev']!=e:continue
  for rr in z['rows']:
   if rr['id']=='self-nonadjacent':
    prior|={tuple(x)for x in rr.get('addedPairs',[])+rr.get('newUnresolvedPairs',[])}
   elif rr['id'].startswith('self-shared'):
    shared|={tuple(x)for x in rr.get('newUnresolvedPairs',[])}
 freeze=set(int(v) for p in shared for v in F[np.asarray(p)].ravel())
 safe=[]
 for i,j in sorted(prior):
  ta=Y[F[i]][None];tb=Y[F[j]][None];axes,valid=ns['axes_at'](ta,tb);g,h=ns['oriented_gaps'](ta,tb,axes);vals=np.where(valid,np.maximum(g,h),-np.inf);k=vals.argmax(1)[0];gap=float(vals[0,k])
  if not np.isfinite(gap) or gap<=ns['EPS']:
   freeze.update(int(x)for x in F[[i,j]].ravel());continue
  n=axes[0,k]*(1 if g[0,k]>=h[0,k]else -1.);margin=min(1e-5,gap*.5);safe.append((i,j,n,margin))
 print('PAIR CUTS',len(prior),len(shared),len(safe),'frozen',len(freeze),flush=True)
 freeze=np.array(sorted(freeze),int)
 allrec=[];best=None
 for radius,maxMove,reg in [(12,4,.35),(20,6,.35)]:
  ids=np.setdiff1d(np.flatnonzero((dist<=radius)&~pin&(N(D)>1e-8)),freeze);nverts=len(ids);nv=3*nverts;vm=np.full(len(X),-1,int);vm[ids]=np.arange(nverts);fi=np.flatnonzero((vm[F]>=0).any(1));ei=np.flatnonzero((vm[E]>=0).any(1));Fr=F[fi];Er=E[ei];Frvm=vm[Fr];Ervm=vm[Er]
  def matV(idx,coef,rhs,n):
   idx=np.asarray(idx);coef=np.asarray(coef);assert coef.shape==idx.shape+(3,), (idx.shape,coef.shape)
   cols=np.where(idx[:,:,None]>=0,3*idx[:,:,None]+np.arange(3),-1)
   return mat(cols.reshape(len(idx),-1),coef.reshape(len(idx),-1),rhs,n)
  # Full set of vertices, affected edge midpoints and face centroids, plus target sub-face samples.
  bar=np.array([[i/4,j/4,1-(i+j)/4]for i in range(5)for j in range(5-i)])
  sid=np.r_[np.c_[ids,ids,ids],np.c_[Er,Er[:,0]],Fr,np.repeat(F[FF],len(bar),axis=0)];sb=np.r_[np.c_[np.ones(len(ids)),np.zeros((len(ids),2))],np.c_[np.full((len(Er),2),.5),np.zeros(len(Er))],np.full((len(Fr),3),1/3),np.tile(bar,(len(FF),1))]
  svm=vm[sid];sample=lambda z:(z[sid]*sb[:,:,None]).sum(1);S=sample(X);old=sample(Y);bound={};baseline={}
  for k,B in bones.items():
   sr=np.maximum(-B.signed(S,False),0);d=B.signed(old,True,maxMove+1);baseline[k]=np.maximum(-d,0)-sr;bound[k]=(sr,np.maximum(baseline[k],.1)+sr)
  def evaluate(z,label,checkBone=True):
   q=(z*s).astype('<f4').astype(float)/s;q[pin]=Y[pin];rr=areaR(q,F,F0);ee=edgeR(q,E,L);ad=excess(rr);ed=excess(ee);dif=q-Y
   record={'label':label,'areaBad':int((ad>0).sum()),'edgeBad':int((ed>0).sum()),'areaWorse':int((ad>EA+1e-5).sum()),'edgeWorse':int((ed>EE+1e-5).sum()),'newArea':int(((ad>0)&(EA==0)).sum()),'newEdge':int(((ed>0)&(EE==0)).sum()),'invertedVsStock':int((np.einsum('ij,ij->i',area(q,F),n0)<0).sum()),'outerAreaBad':int((ad[FF]>0).sum()),'outerAreaExcess':float(ad[FF].sum()),'targetExtentPx':float(proj(q*s,Q,cam['w'],cam['h'])[tv,0].min()-beforeExtent),'moved':int((N(dif)>1e-9).sum()),'maxMoveMm':float(N(dif).max()),'fixedErrorMm':float(N(dif[pin]).max()),'bone':{}}
   record['shapePass']=not any(record[k]for k in ['areaWorse','edgeWorse','newArea','newEdge','invertedVsStock'])
   if checkBone and record['shapePass']:
    now=sample(q)
    for k,B in bones.items():
     sr,allow=bound[k];new=np.maximum(-B.signed(now),0)-sr;old=baseline[k];record['bone'][k]={'new':int(((new>.1)&(old<=.1)).sum()),'worse':int((new>np.maximum(.1,old)+1e-6).sum()),'maxAdditional':float(new.max())}
   record['pass']=record['shapePass'] and len(record['bone'])==3 and all(not x['new'] and not x['worse'] for x in record['bone'].values())
   return record,q
  def constraints(lam):
   q=Y.copy();q[ids]+=np.einsum("ijk,ik->ij",M[ids],lam.reshape(-1,3));u=q[Fr[:,1]]-q[Fr[:,0]];v=q[Fr[:,2]]-q[Fr[:,0]];cr=np.cross(u,v);l=N(cr);n=cr/np.maximum(l[:,None],1e-20);ratio=l/F0[fi];g1=np.cross(v,n)/F0[fi,None];g2=np.cross(n,u)/F0[fi,None];g=np.stack([-g1-g2,g1,g2],1)
   coeff=np.einsum('ijk,ijkl->ijl',g,M[Fr]);d=q[Er[:,1]]-q[Er[:,0]];le=N(d);re=le/L[ei];g0=d/np.maximum(le[:,None],1e-20)/L[ei,None];ge=np.stack([-g0,g0],1);ce=np.einsum('ijk,ijkl->ijl',ge,M[Er])
   # Relative stock band; zero stock violations must remain zero exactly.
   curFull=np.zeros((len(X),3));curFull[ids]=lam.reshape(-1,3);af=np.sum(coeff*curFull[Fr],axis=(1,2));ae=np.sum(ce*curFull[Er],axis=(1,2))
   loA=np.minimum(ar[fi],.5);hiA=np.maximum(ar[fi],2);loE=np.minimum(er[ei],.5);hiE=np.maximum(er[ei],2)
   am=np.zeros_like(coeff);em=np.zeros_like(ce)
   # Conservative buffer per axial mm of the candidate, relative to rest local dimensions.
   # Exact shape gate remains unchanged; zero coefficients retain the exact source.
   am[:,:,0]=.0003/np.maximum(np.sqrt(F0[fi,None]),.10)
   em[:,:,0]=.0003/np.maximum(L[ei,None],.10)
   mats=[matV(Frvm,coeff+am,hiA-ratio+af,nv),matV(Frvm,-coeff+am,ratio-loA-af,nv),matV(Ervm,ce+em,hiE-re+ae,nv),matV(Ervm,-ce+em,re-loE-ae,nv)]
   # Moving exact bone STL SDF sampled at affected vertices/edges/faces; add
   # linearized planes for any point which could exceed its relative allowance.
   pos=sample(q)
   for k,B in bones.items():
    sr,allow=bound[k];sd=B.signed(pos,True,maxMove+1);ix=np.flatnonzero(sd+allow<maxMove+0.5)
    if len(ix):
     g=B.grad(pos[ix]);co=np.einsum('ij,ikjl->ikl',g,M[sid[ix]])*sb[ix,:,None];shift=np.sum(co*curFull[sid[ix]],axis=(1,2))
     mats.append(matV(svm[ix],-co,sd[ix]+allow[ix]-shift,nv))
   return mats,coeff,ratio
  # Coherent scalar field; limit differences of nearby free/zero outside coefficients.
  mat0=[]
  for k in range(3):
   c=np.stack([M[Er[:,0],k],-M[Er[:,1],k]],axis=1);dif=np.maximum(.12,.30*L[ei])
   mat0.extend([matV(Ervm,c,dif,nv),matV(Ervm,-c,dif,nv)])
  # Bone-anchored axis, bounded transverse accommodation (26.6 degrees per plane).
  # Axial coefficient nonnegative; two transverse coefficients may adapt.
  for k in [1,2]:
   ix=np.c_[3*np.arange(nverts),3*np.arange(nverts)+k]
   for sign in [-1.,1.]:
    mat0.append(mat(ix,np.tile([-.5,sign],(nverts,1)),np.zeros(nverts),nv))
  sf=[];sv=[];safeB=[]
  for i,j,n,margin in safe:
   for va in F[i]:
    for vb in F[j]:
     co=[n@M[va],-n@M[vb]];rhs=float((Y[vb]-Y[va])@n-margin);assert rhs>=-1e-8
     sf.append([vm[va],vm[vb]]);sv.append(co);safeB.append(max(rhs,0.))
  if sf:mat0.append(matV(sf,sv,safeB,nv))
  zeros=np.zeros(nv);m0,c0,r0=constraints(zeros);obj=np.zeros(nv);obj[::3]=reg;idx=np.flatnonzero(np.isin(fi,FF)&((ar[fi]<.5)|(ar[fi]>2)))
  for k in idx:
   ii=Frvm[k];ok=ii>=0;np.add.at(obj,(3*ii[ok,None]+np.arange(3)).ravel(),((1 if ar[fi[k]]>2 else -1)*c0[k,ok]*16/max(1,len(idx))).ravel())
  # Maximize the worst actual visible projected x shift across all outer vertices.
  # Perspective is handled exactly as an affine clip-space inequality for a fixed pixel target;
  # t is a conservative camera-right world-space displacement surrogate, validated in actual pixels.
  targetV=tv;projX=Y@xaxis;mv=float(projX[targetV].min())
  near=targetV[projX[targetV]<=mv+8.]
  print('tip IDs',tip.tolist(),'near',len(near),'in region',int((vm[near]>=0).sum()),'frozen',np.intersect1d(tip,freeze).tolist(),flush=True)
  tx=matV(vm[near,None],-np.einsum('i,nij->nj',xaxis,M[near])[:,None,:],projX[near]-mv,nv)
  tipA=hstack([tx[0],csr_matrix(np.ones((len(near),1)))],format='csr')
  obj=np.r_[obj,-100.]
  globalBounds=[v for m in N(D[ids]) for v in [(0,min(m,maxMove/np.sqrt(1.5))),(-maxMove/2,maxMove/2),(-maxMove/2,maxMove/2)]]
  log=[];ctr=np.einsum('ijk,ij->ik',M[ids],seed[ids]-Y[ids]);assert set(changedSeed).issubset(set(ids));center=ctr.ravel()
  q0,q0pos=evaluate(seed,'verified-seed');assert q0['pass'];selected=(q0,q0pos);trust=.15
  print('LP cone trust region',e,radius,maxMove,nverts,len(fi),len(ei),len(sid),flush=True)
  for itr in range(22):
   m0,_,_=constraints(center);U0=vstack([a for a,b in mat0+m0],format='csr');U=vstack([hstack([U0,csr_matrix((U0.shape[0],1))],format='csr'),tipA],format='csr');rhs=np.concatenate([b for a,b in mat0+m0]+[tx[1]])
   bounds=[(max(lo,x-trust),min(hi,x+trust))for x,(lo,hi) in zip(center,globalBounds)]+[(0,4.)]
   sol=linprog(obj,A_ub=U,b_ub=rhs,bounds=bounds,method='highs',options={'time_limit':12})
   if sol.x is None:
    log.append({'iteration':itr,'solver':str(sol.message)});trust*=.5
    if trust<.02:break
    continue
   goal=sol.x[:-1];accepted=False
   for factor in [1,.5,.25,.125,.0625,.03125]:
    lam=center+factor*(goal-center);v=Y.copy();v[ids]+=np.einsum("ijk,ik->ij",M[ids],lam.reshape(-1,3));q,qpos=evaluate(v,f'r{radius}-m{maxMove}-i{itr}-{factor}');q['iteration']=itr;log.append(q)
    if q['pass'] and q['outerAreaExcess']<=float(EA[FF].sum())+1e-7 and q['targetExtentPx']>max(1e-5,selected[0]['targetExtentPx']+1e-5 if selected else 1e-5):
     center=lam;selected=(q,qpos);accepted=True;print('accepted',e,itr,q['targetExtentPx'],q['outerAreaExcess'],q['maxMoveMm'],factor,flush=True);break
   if accepted:trust=min(.30,trust*1.06)
   else:
    trust*=.5;print('step rejected',e,itr,trust,'target',float(sol.x[-1]),flush=True)
    if trust<.008:break
  rec={'radius':radius,'maxMove':maxMove,'regionVertices':nverts,'trials':log,'selected':None}
  if selected:
   bestR,bestQ=selected;pth=OUT/f'{e}-r{radius}-m{maxMove}.f32';pth.write_bytes((bestQ*s).astype('<f4').tobytes());bestR['sha']=H(pth.read_bytes());bestR['file']=pth.name;rec['selected']=bestR
   if best is None or bestR['targetExtentPx']>best[0]['targetExtentPx']:best=selected
  allrec.append(rec);print('selected',e,radius,rec['selected'],flush=True)
  (OUT/f'{e}-screen-partial.json').write_text(json.dumps(allrec,indent=2))
 results.append({'elev':e,'plane':53,'stockOuterAreaExcess':float(EA[FF].sum()),'stockOuterAreaBad':int((EA[FF]>0).sum()),'sourceHashes':{k:r[k]['sha']for k in ['rest','positions','faces','weights']},'regionTrials':allrec,'best':best[0]if best else None})
 (OUT/'screen.json').write_text(json.dumps({'scope':__doc__,'rows':results,'complete':len(results)==2,'releaseReady':False},indent=2))

