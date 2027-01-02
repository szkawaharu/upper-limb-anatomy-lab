"""Controlled one-sided versus two-sided contact-plane feasibility test at
measured 135°, rebuilt independently from original source charts. Deltoid
true source owners and inherited serratus static proxy points unchanged.
Exact source parent classification in actual source-conforming partitions;
linearized contact and material guards, followed by independent numerical
finite candidate checks. Not a final full-body/contact/visual release gate."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,itertools,sys,time,subprocess,re,vtk,importlib.util
from fractions import Fraction as FR
from functools import lru_cache
from scipy.sparse import coo_matrix,csr_matrix,hstack,vstack,eye
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
G=Path('../grid1830');D=Path('../grid1400');A=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-midpoint0030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('def evaluate(Y)')])
s=Path('research/pec_three_exact_contact1230.py').read_text();ns={'Q':FR,'Fraction':FR,'np':np};exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'source-exact','exec'),ns);classifyQ=ns['classifyQ'];ns={};s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")],{'np':np},ns);sat=ns['sat']
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
class Chart:
 def __init__(self,path,c):
  z=np.load(path);self.c=c;self.Y=z['field'];self.lo=z['lo'];self.n=z['n'];self.h=float(z['step']);self.T=z['referenceRotation'];self.N=len(self.Y);self.coord=np.indices(tuple(self.n)).reshape(3,-1).T;self.ia,self.ib=tetra_edges(self.n)
  self.fixed=np.union1d(z['pinScapula'],z['pinHumerus'])if c==0 else z['staticNodes'];self.owner=self.Y[self.fixed].copy()
  if c==0:self.req=np.ones((len(self.ia),7),bool)
  else:
   occ=np.tile(z['retained'].ravel(),6);bd=np.tile(z['boundary'].ravel(),6);self.req=np.c_[np.repeat(occ[:,None],4,axis=1),np.repeat(bd[:,None],2,axis=1),np.ones((len(occ),1),bool)]
  assert self.req.shape==(len(self.ia),7)
 def W(self,X):
  j,w=weights(X,self.lo,self.n,self.h);return coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),self.N)).tocsr()
 def material(self,Y):
  global T;T=self.T;vv=scalar(J(Y,self.ia,self.ib,self.h));bad=(vv<lim)&self.req;return dict(bad=int(bad.any(1).sum()),counts=bad.sum(0).tolist(),monoMin=float(vv[:,6].min()),ownerExact=bool(np.array_equal(Y[self.fixed],self.owner)))
charts=[Chart(G/'deltoid-fresh1351830.npz',0),Chart(G/'serratus-fresh1351830-h12.npz',1)];offset=np.r_[0,np.cumsum([x.N for x in charts])];N=int(offset[-1]);base=[c.Y.copy()for c in charts];assert all(not c.material(y)['bad']for c,y in zip(charts,base))
def global_W(c,W):
 z=W.tocoo();return coo_matrix((z.data,(z.row,z.col+offset[c])),shape=(W.shape[0],N)).tocsr()
def svector(W,grad):
 z=W.tocoo();return coo_matrix(((z.data[:,None]*grad[z.row]).ravel(),(np.repeat(z.row,3),(z.col[:,None]*3+np.arange(3)).ravel())),shape=(W.shape[0],3*N)).tocsr()
# Exact original raw source and conforming partitions for three surfaces.
class Surface:
 def __init__(self,k,c,X,F,pa,raw,Fraw):
  self.k=k;self.c=c;self.X=X;self.F=F;self.pa=pa;self.raw=raw;self.Fraw=Fraw;self.rawmm=np.c_[-(raw[:,0]+14),1.7/S+raw[:,2]-1341,raw[:,1]+72+.08/S];self.W=charts[c].W(X);self.rawMesh=nd.Mesh(self.rawmm,Fraw)
  self.samples=np.r_[self.rawmm,self.rawmm[Fraw].mean(1)];self.sampleW=charts[c].W(self.samples)
  self.bin=np.floor(self.samples/3).astype(int)
  self.fa=G/(k+'-joint-faces.u32');F.astype('<u4').tofile(self.fa)
 @lru_cache(None)
 def orig(self,i):
  a,b,c=map(lambda x:FR.from_float(float(x)),self.raw[i]);scale=FR(111,20000);return (-(a+14)*scale,FR(17,10)+(c-1341)*scale,(b+72)*scale+FR(2,25))
 def update(self,Y):
  self.Y=self.W@Y[self.c];self.vp=G/(self.k+'-joint-posed.f64');(self.Y*S).astype('<f8').tofile(self.vp);self.world=self.Y*S
 def posedQ(self,i):return tuple(FR.from_float(float(x))for x in self.world[i])
CP=D/'shared-midpost-canonical-partition-h6-p000';CS='shared-midpost-canonical-partition2100';ca=np.load(CP/(CS+'.npz'));cr=json.load(open(CP/(CS+'.json')));assert H(ca['faces'].tobytes())==cr['facesSHA']and H(ca['parent'].tobytes())==cr['parentsSHA']and cr['closedEdgeIncidence2']and cr['exactAreaConservedAllNondegenerateCutParents'];cx=ca['source'].astype(float)/S;cf=ca['faces'];cp=ca['parent'];ranges=json.load(open(D/'shared-midpost-canonical2100/manifest.json'))['ranges'];surfaces=[]
for rg in ranges:
 k=rg['id'];sel=(cp>=rg['faceStart'])&(cp<rg['faceEnd']);ff=cf[sel];ids=np.union1d(np.arange(rg['vertexStart'],rg['vertexEnd']),np.unique(ff));F0=np.searchsorted(ids,ff).astype('<u4');raw=np.fromfile(A/f'{k}-rawAtlas.bin','<f8').reshape(-1,3);Fraw=np.fromfile(A/f'{k}-faces.bin','<u4').reshape(-1,3);surfaces.append(Surface(k,0,cx[ids],F0,(cp[sel]-rg['faceStart']).astype(int),raw,Fraw))
P=G/'serratus';C=G/'serratus-cut';sc=np.fromfile(C/'fresh-source-mm.bin','<f8').reshape(-1,3);sf=np.fromfile(C/'cut-faces.bin','<u4').reshape(-1,3);pa=np.fromfile(C/'cut-parents.bin','<u4');raw=np.fromfile(P/'rawAtlas.bin','<f8').reshape(-1,3);Fraw=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);assert len(sc)==308774 and len(sf)==617548
surfaces.append(Surface('v58Serratus',1,sc,sf,pa,raw,Fraw))
# Stock unchanged other-muscle audit. Exact source and posed file SHA.
sr=json.load(open(R/'receipt.json'));pose=next(x for x in sr['poses']if x['angle']==135);rig=pose['meta']['bones'];stock={}
for r in sr['source']:
 k=r['id']
 if k in [x.k for x in surfaces]:continue
 p=R/'reference'/r['files']['rest']['name'];ff=R/'reference'/r['files']['faces']['name'];pp=R/pose['files'][k]['name'];assert H(p.read_bytes())==r['files']['rest']['sha']and H(ff.read_bytes())==r['files']['faces']['sha']and H(pp.read_bytes())==pose['files'][k]['sha']
 stock[k]=(np.fromfile(p,'<f4').reshape(-1,3),np.fromfile(ff,'<u4').reshape(-1,3),np.fromfile(pp,'<f4').reshape(-1,3),ff,pp)
def exact_pairs(a,b,joint,makeguides=True):
 if joint:
  k=b.k;F=b.F;srcF=b.Fraw;X=b.world;vp=b.vp;fp=b.fa;sourceB=b.orig;parentB=b.pa
 else:
  k=b[0];src,F,X,fp,vp=stock[k];srcF=F;parentB=np.arange(len(F))
  @lru_cache(None)
  def sourceB(i):return tuple(FR.from_float(float(x))for x in src[i])
 if np.any(a.world.min(0)>X.max(0))or np.any(a.world.max(0)<X.min(0)):return dict(A=a.k,B=k,count=0,unresolved=0),[]
 exe='../contact1000/strict-triangle-f641600' if joint else '../contact1000/strict-triangle-mixed1600';out=G/'pairtmp.u32';q=json.loads(subprocess.check_output([exe,str(a.vp),str(a.fa),str(vp),str(fp),str(out)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);out.unlink();assert len(pairs)==q['exactCandidates']
 @lru_cache(None)
 def av(i):return a.posedQ(i)
 @lru_cache(None)
 def bv(i):return tuple(FR.from_float(float(x))for x in X[i])
 @lru_cache(None)
 def orig(i,j):return classifyQ([a.orig(int(v))for v in a.Fraw[i]],[sourceB(int(v))for v in srcF[j]])[0]
 hits={};unc=0
 for i,j in pairs:
  i,j=int(i),int(j);cls=classifyQ([av(int(t))for t in a.F[i]],[bv(int(t))for t in F[j]])[0]
  if cls=='separated':continue
  if cls=='degenerate':unc+=1;continue
  pa,pb=int(a.pa[i]),int(parentB[j]);cl=orig(pa,pb)
  if cl=='degenerate':unc+=1;continue
  if cl!='separated':continue
  if not makeguides:hits[(pa,pb)]=None;continue
  U=a.Y[a.F[i]];V=X[F[j]].astype(float)/S;gap,axis=sat(U,V);need=max(.05-gap,.05)
  old=hits.get((pa,pb))
  if old is None or need>old[0]:hits[(pa,pb)]=(need,i,j,axis)
 # Choose representative per material source bin on both sides, retain
 # opposing vertices; no previous rejected contact geometry is reused.
 seen={}
 for h0 in hits.values():
  if h0 is None:continue
  need,i,j,axis=h0;xa=a.X[a.F[i]];xb=b.X[F[j]] if joint else src[F[j]].astype(float)/S;key=(*np.floor(xa.mean(0)/4).astype(int),*np.floor(xb.mean(0)/4).astype(int))
  if key not in seen or need>seen[key][0]:seen[key]=h0
 guides=[]
 for need,i,j,axis in seen.values():
  A0=a.X[a.F[i]];B0=b.X[F[j]] if joint else None;Bpos=X[F[j]].astype(float)/S
  wa=global_W(a.c,charts[a.c].W(A0));wb=global_W(b.c,charts[b.c].W(B0))if joint else None
  Apos=a.Y[a.F[i]]
  if joint:
   ii,jj=np.indices((3,3));ii=ii.ravel();jj=jj.ravel();W=wa[ii]-wb[jj];rhs=(Bpos[jj]-Apos[ii])@axis-.05
  else:W=wa;rhs=float((Bpos@axis).min()-.05)-Apos@axis
  guides.append((svector(W,np.repeat(axis[None],len(rhs),axis=0)),rhs,joint))
 return dict(A=a.k,B=k,count=len(hits),unresolved=unc,guides=len(guides)),guides
def contacts(Y,makeguides=True):
 for a in surfaces:a.update(Y)
 rows=[];guides=[]
 for a in surfaces[:2]:
  q,r=exact_pairs(a,surfaces[2],True,makeguides);rows.append(q);guides+=r
 for a in surfaces:
  for b in stock:
   q,r=exact_pairs(a,(b,),False,makeguides);rows.append(q);guides+=r
 return rows,guides
# Source-relative clearance, independent of the source triangle contacts.
ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bn={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bn.update({x['id']:x['file']for x in mm});assert len(bn)==82
def samples(V,F):
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.r_[V[I],V[E].mean(1),V[F].mean(1)]
B=[]
for k,fn in bn.items():
 path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==ix[path.stem]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(path));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
 q=rig.get(k);rot=Rotation.from_quat(q['q'])if q else Rotation.identity();bp=np.asarray(q['p'])/S if q else np.zeros(3);br=np.asarray(q['rest'])/S if q else np.zeros(3);Z=rot.apply(V-br)+bp;B.append((k,V,F,rot,bp,br,Z,None))
def bbox(X,V,pad):return ((X>=V.min(0)-pad)&(X<=V.max(0)+pad)).all(1)
def reserve(M,X,V):
 d=np.zeros(len(X));unc=np.zeros(len(X),bool);i=bbox(X,V,1.)
 if i.any():
  x,_,_,f,_=M.query(X[i],threads=3);d[i]=np.maximum(-x,0);unc[i]=(f!=0)&(abs(x)>1e-6)
 return d,unc
def pick(ex,ok,bins):
 seen={}
 for i in np.flatnonzero(ok):
  key=(*bins[i],bool(ex[i]>.1))
  if key not in seen or ex[i]>ex[seen[key]]:seen[key]=i
 return np.array(list(seen.values()),int)
def bone_planes(Y,make=True,trust=1.5):
 rows=[];WW=[];bb=[];allow=[]
 for a in surfaces:
  P=a.sampleW@Y[a.c];V=a.W@Y[a.c];near=[b for b in B if (b[6].max(0)>=V.min(0)-trust-1).all()and(b[6].min(0)<=V.max(0)+trust+1).all()]
  with nd.Mesh(V,a.F)as M:
   for k,U,F,rot,bp,br,Z,_ in near:
    Q=rot.inv().apply(P-bp)+br;idx=np.flatnonzero(bbox(Q,U,trust+1));cnt=0;unc=0
    if len(idx):
     with nd.Mesh(U,F)as bm:
      ds,us=reserve(bm,a.samples[idx],U);d,fi,bc,fl,_=bm.query(Q[idx],threads=3)
     bad=((fl!=0)&(abs(d)>1e-6))|us;ex=np.maximum(-d,0)-ds;rows.append(dict(muscle=a.k,bone=k,direction='forward',sampleCount=len(idx),adverse=int((ex>.1).sum()),uncertain=int(bad.sum())))
     if make:
      pt=np.einsum('ij,ijk->ik',bc,U[F[fi]]);v=Q[idx]-pt;L=np.linalg.norm(v,axis=1);grad=rot.apply(v/np.maximum(L[:,None],1e-20))*np.sign(d)[:,None];slack=-(d+ds);jj=pick(slack,(~bad)&(L>1e-10)&(d<trust+.25),a.bin[idx])
      if len(jj):WW.append(svector(global_W(a.c,a.sampleW[idx[jj]]),-grad[jj]));bb.extend(.1-slack[jj]);allow.extend(slack[jj]>.1)
    # Only faces potentially in current chart bbox. Same actual/original
    # source bone witnesses, forward plus reciprocal, no arbitrary depth waiver.
    low=V.min(0)-trust-1;high=V.max(0)+trust+1;ff=F[((Z[F].min(1)<=high)&(Z[F].max(1)>=low)).all(1)]
    if not len(ff):continue
    Q0=samples(Z,ff);QS=samples(U,ff);sel=bbox(Q0,V,trust+1)
    if not sel.any():continue
    Q0=Q0[sel];QS=QS[sel];rs,us=reserve(a.rawMesh,QS,a.rawmm);d,fi,bc,fl,_=M.query(Q0,threads=3);bad=((fl!=0)&(abs(d)>1e-6))|us;ex=np.maximum(-d,0)-rs;rows.append(dict(muscle=a.k,bone=k,direction='reciprocal',sampleCount=len(Q0),adverse=int((ex>.1).sum()),uncertain=int(bad.sum())))
    if make:
     src=np.einsum('ij,ijk->ik',bc,a.X[a.F[fi]]);pt=np.einsum('ij,ijk->ik',bc,V[a.F[fi]]);v=Q0-pt;L=np.linalg.norm(v,axis=1);grad=v/np.maximum(L[:,None],1e-20)*np.sign(d)[:,None];slack=-(d+rs);jj=pick(slack,(~bad)&(L>1e-10)&(d<trust+.25),np.floor(src/3).astype(int))
     if len(jj):WW.append(svector(global_W(a.c,charts[a.c].W(src[jj])),grad[jj]));bb.extend(.1-slack[jj]);allow.extend(slack[jj]>.1)
  print('bone',a.k,'near',len(near),'adverse',sum(q['adverse']for q in rows if q['muscle']==a.k),flush=True)
 return rows,(vstack(WW,format='csr'),np.asarray(bb),np.asarray(allow,bool))if WW else (csr_matrix((0,3*N)),np.empty(0),np.empty(0,bool))
def material_matrix(c,Y,active,trust):
 global T;T=c.T;mark=np.zeros(c.N,bool);mark[active]=True;loc=np.full(c.N,-1,int);loc[active]=np.arange(len(active));aff=np.flatnonzero(mark[c.ia].any(1)|mark[c.ib].any(1));vals,GJ=scalar(J(Y,c.ia[aff],c.ib[aff],c.h),True);aa=loc[c.ia[aff]];bb=loc[c.ib[aff]];cg=GJ.transpose(0,1,3,2).reshape(-1,9)/c.h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff)*7),9);M=coo_matrix((np.r_[cg[la],-cg[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,3*len(active))).tocsr();b=(vals-lim).ravel();req=c.req[aff].ravel();assert b[req].min(initial=0)>-1e-8;b=np.maximum(b,0);b-=np.minimum(.00005,b*.4);sel=req&(b<np.asarray(abs(M).sum(1)).ravel()*trust+1e-9);return M[sel],b[sel]
def solve(Y,guides,MB,bB,allowed,trust,twoSided):
 from scipy.sparse import block_diag
 mats=[q[0]for q in guides];bs=[q[1]for q in guides];ng=len(mats);joint=np.array([q[2]for q in guides]);M0=vstack(mats,format='csr');b0=np.concatenate(bs);sl0=coo_matrix((-np.ones(len(b0)),(np.arange(len(b0)),np.repeat(np.arange(ng),[m.shape[0]for m in mats]))),shape=(len(b0),ng)).tocsr()
 active=[];blocks=[];rhs=[];smooth=[];srhs=[]
 support=np.unique(np.r_[M0.indices//3,MB.indices//3])
 for c in charts:
  if c.c==1 and not twoSided:
   active.append(np.empty(0,int));blocks.append(csr_matrix((0,0)));rhs.append(np.empty(0));smooth.append(csr_matrix((0,0)));srhs.append(np.empty(0));continue
  x0=support[(support>=offset[c.c])&(support<offset[c.c+1])]-offset[c.c];x=set(x0.tolist())
  for i in x0:
   for ax in range(3):
    for s in [-1,1]:
     v=c.coord[i].copy();v[ax]+=s
     if (v>=0).all()and(v<c.n).all():x.add(np.ravel_multi_index(v,tuple(c.n)))
  aa=np.setdiff1d(np.array(sorted(x)),c.fixed);active.append(aa);M,b=material_matrix(c,Y[c.c],aa,trust);blocks.append(M);rhs.append(b)
  loc=np.full(c.N,-1,int);loc[aa]=np.arange(len(aa));rr=[];cc=[];vv=[];sb=[]
  for i in aa:
   for ax in range(3):
    for sg in [-1,1]:
     v=c.coord[i].copy();v[ax]+=sg
     if (v<0).any()or(v>=c.n).any():continue
     j=np.ravel_multi_index(v,tuple(c.n))
     if loc[j]>=0 and j<i:continue
     for k in range(3):
      for sg0 in [-1,1]:
       rr.append(len(sb));cc.append(3*loc[i]+k);vv.append(sg0)
       if loc[j]>=0:rr.append(len(sb));cc.append(3*loc[j]+k);vv.append(-sg0)
       sb.append(trust*.5)
  smooth.append(coo_matrix((vv,(rr,cc)),shape=(len(sb),3*len(aa))).tocsr());srhs.append(np.array(sb))
 cols=np.concatenate([(offset[c.c]+a)[:,None]*3+np.arange(3)for c,a in zip(charts,active)]).ravel();nv=len(cols);MM=block_diag(blocks,format='csr');MS=block_diag(smooth,format='csr');na=int(allowed.sum());ns=ng+na;Z=lambda m,n:csr_matrix((m,n));I=eye(nv,format='csr');S0=hstack([sl0,Z(len(b0),na)]);SB=coo_matrix((-np.ones(na),(np.flatnonzero(allowed),ng+np.arange(na))),shape=(len(bB),ns)).tocsr()
 M=vstack([hstack([MM,Z(MM.shape[0],nv+ns)]),hstack([MS,Z(MS.shape[0],nv+ns)]),hstack([M0[:,cols],Z(len(b0),nv),S0]),hstack([MB[:,cols],Z(len(bB),nv),SB]),hstack([I,-I,Z(nv,ns)]),hstack([-I,-I,Z(nv,ns)])],format='csr')
 q=linprog(np.r_[np.zeros(nv),np.full(nv,.001),np.where(joint,2.,1.),np.full(na,.3)],A_ub=M,b_ub=np.r_[np.concatenate(rhs),np.concatenate(srhs),b0,bB,np.zeros(2*nv)],bounds=[(-trust,trust)]*nv+[(0,trust)]*nv+[(0,None)]*ns,method='highs-ipm',options={'time_limit':70})
 meta=dict(success=bool(q.success),message=q.message,twoSided=twoSided,active=[len(a)for a in active],jointGuides=int(joint.sum()),otherGuides=int((~joint).sum()),boneGuards=len(bB),boneInitiallyAdverse=na,linearConstraints=M.shape[0])
 if not q.success:return None,meta
 x=q.x[2*nv:];meta.update(jointSlack=float(x[:ng][joint].sum()),otherSlack=float(x[:ng][~joint].sum()),boneSlack=float(x[ng:].sum()),objective=float(q.fun))
 delta=np.zeros((N,3));delta.ravel()[cols]=q.x[:nv];return [delta[offset[c.c]:offset[c.c+1]]for c in charts],meta
def count(rows):
 return sum(q['count']for q in rows if q['B']=='v58Serratus'),sum(q['count']for q in rows if q['B']!='v58Serratus'),sum(q['unresolved']for q in rows)
def bcount(rows):return sum(q['adverse']for q in rows),sum(q['uncertain']for q in rows)
start=time.time();cr,guides=contacts(base);br,(MB,bB,allowed)=bone_planes(base);baseC=count(cr);baseB=bcount(br);print('initial',baseC,baseB,'guides',len(guides),'bone',len(bB),flush=True);report=dict(scope=__doc__,baselineContacts=cr,baselineBone=br,baselineCM=baseC,baselineBM=baseB,baselineMaterial=[c.material(y)for c,y in zip(charts,base)],trials=[],releaseReady=False);out=G/'joint-serratus-two1830.json';out.write_text(json.dumps(report,indent=2)+'\n')
for two in [True]:
 delta,meta=solve(base,guides,MB,bB,allowed,1.25,two);row=dict(lp=meta,finite=[]);print('LP',meta,flush=True)
 report['trials'].append(row);out.write_text(json.dumps(report,indent=2)+'\n')
 if delta is not None:
  for alpha in [.5,.25,.125]:
   Y=[y+alpha*d for y,d in zip(base,delta)];material=[c.material(y)for c,y in zip(charts,Y)]
   if any(q['bad']or not q['ownerExact']for q in material):row['finite'].append(dict(alpha=alpha,material=material,rejected='material'));continue
   co,_=contacts(Y,False);cc=count(co);r=dict(alpha=alpha,material=material,contacts=co,contactCounts=cc);row['finite'].append(r);print('contact trial',alpha,cc,flush=True);out.write_text(json.dumps(report,indent=2)+'\n')
   if cc[0]>=baseC[0] or cc[1]>baseC[1] or cc[2]!=0:
    r['rejected']='joint or other contact count worsened or unresolved; no need duplicate bone measurement';out.write_text(json.dumps(report,indent=2)+'\n');continue
   bo,_=bone_planes(Y,False);bc=bcount(bo);r.update(bone=bo,boneCounts=bc);print('bone trial',alpha,bc,flush=True);out.write_text(json.dumps(report,indent=2)+'\n')
   # Only a numerical diagnostic. Full source-separated pair identity,
   # all exact encoded densities, visual and physical devices remain separate.
   if cc[0]<baseC[0] and cc[1]<=baseC[1] and bc[0]<=baseB[0] and cc[2]==0 and bc[1]==0:
    r['promisingDiagnostic']=True
    # Save only temporarily to run actual exact full gates if time allows.
    for c,y,k in zip(charts,Y,['deltoid','serratus']):
     z=np.load(G/('deltoid-fresh1351830.npz'if c.c==0 else 'serratus-fresh1351830-h12.npz'));dct={k0:z[k0]for k0 in z.files};dct['field']=y;np.savez_compressed(G/(f'joint-{two}-{alpha}-{k}.npz'),**dct)
    break
   if time.time()-start>640:break
 out.write_text(json.dumps(report,indent=2)+'\n')
 if time.time()-start>640:break
for a in surfaces:a.rawMesh.close()
print('DONE',time.time()-start,flush=True)
