"""Fresh source-local two-sided H6/H3 serratus-deltoid diagnostic at135.
Protect every potentially new nearby separated triangle by a conservative
linear separating-plane constraint; only joint region supports move.
Exact parent identity checks and local bone guards, no release claim."""
from pathlib import Path
import numpy as np,json,hashlib,gzip,itertools,sys,time,subprocess,re,vtk,importlib.util
from fractions import Fraction as FR
from functools import lru_cache
from scipy.sparse import coo_matrix,csr_matrix,hstack,vstack,eye
from scipy.optimize import linprog
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy
G=Path('../grid1900');D=Path('../grid1400');A=Path('../grid1500/deltoid-raw');R=Path('/tmp/stock-midpoint0030');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')]);exec(s[s.index('def tetra_edges('):s.index('def metrics(')])
s=Path('research/20261231-2100/shared-local-material-repair2100.py').read_text();exec(s[s.index('def scalar('):s.index('def evaluate(Y)')])
s=Path('research/pec_three_exact_contact1230.py').read_text();ns={'Q':FR,'Fraction':FR,'np':np};exec(compile(s[s.index('def add('):s.index('def fixtures(')].replace('def classify(T,U):','def classifyQ(T,U):').replace('A=exact(T);B=exact(U)','A=T;B=U'),'source-exact','exec'),ns);classifyQ=ns['classifyQ'];ns={};s=Path('research/20261231-2330/direct-close-smooth2330.py').read_text();exec(s[s.index('def sat('):s.index("for k in ['v60DeltMid','v60DeltPost']")],{'np':np},ns);sat=ns['sat']
sp=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(sp);sp.loader.exec_module(nd)
class Chart:
 def __init__(self,path,c):
  z=np.load(path);self.c=c;self.Y=z['field'];self.lo=z['lo'];self.n=z['n'];self.h=float(z['step']);self.T=z['referenceRotation'];self.N=len(self.Y);self.coord=np.indices(tuple(self.n)).reshape(3,-1).T;self.ia,self.ib=tetra_edges(self.n)
  self.fixed=np.union1d(z['pinScapula'],z['pinHumerus'])if c==0 else z['fixed'];self.owner=self.Y[self.fixed].copy()
  self.req=np.ones((len(self.ia),7),bool)
  assert self.req.shape==(len(self.ia),7)
 def W(self,X):
  j,w=weights(X,self.lo,self.n,self.h);return coo_matrix((w.ravel(),(np.repeat(np.arange(len(j)),4),j.ravel())),shape=(len(j),self.N)).tocsr()
 def material(self,Y):
  global T;T=self.T;vv=scalar(J(Y,self.ia,self.ib,self.h));bad=(vv<lim)&self.req;return dict(bad=int(bad.any(1).sum()),counts=bad.sum(0).tolist(),monoMin=float(vv[:,6].min()),ownerExact=bool(np.array_equal(Y[self.fixed],self.owner)))
charts=[Chart(G/'deltoid-fresh1351900.npz',0),Chart(G/'serratus-localh3-fresh1900-meta.npz',1)];offset=np.r_[0,np.cumsum([x.N for x in charts])];N=int(offset[-1]);base=[c.Y.copy()for c in charts];assert all(not c.material(y)['bad']for c,y in zip(charts,base))
# Fixed fresh coarse serratus chart is regenerated from original source.
# Fine H3 boundary is its exact dyadic interpolation; only interior free
# nodes may participate. Outside the H3 box the derivative is exactly zero.
coarse=np.load(G/'serratus-fresh1351900-h12.npz');patchLo=charts[1].lo;patchHi=patchLo+(charts[1].n-1)*charts[1].h
def inside(X):return ((X>=patchLo-1e-10)&(X<=patchHi+1e-10)).all(1)
def weight(c,X):
 if c==0:return charts[0].W(X)
 sel=inside(X);ii=np.flatnonzero(sel)
 if not len(ii):return csr_matrix((len(X),charts[1].N))
 qq=charts[1].W(np.clip(X[ii],patchLo,patchHi)).tocoo();return coo_matrix((qq.data,(ii[qq.row],qq.col)),shape=(len(X),charts[1].N)).tocsr()
def base_at(c,X):
 if c==0:return charts[0].W(X)@base[0]
 j,w=weights(X,coarse['lo'],coarse['n'],float(coarse['step']));return np.einsum('ij,ijk->ik',w,coarse['field'][j])
def global_W(c,W):
 z=W.tocoo();return coo_matrix((z.data,(z.row,z.col+offset[c])),shape=(W.shape[0],N)).tocsr()
def svector(W,grad):
 z=W.tocoo();return coo_matrix(((z.data[:,None]*grad[z.row]).ravel(),(np.repeat(z.row,3),(z.col[:,None]*3+np.arange(3)).ravel())),shape=(W.shape[0],3*N)).tocsr()
# Exact original raw source and conforming partitions for three surfaces.
class Surface:
 def __init__(self,k,c,X,F,pa,raw,Fraw):
  self.k=k;self.c=c;self.X=X;self.F=F;self.pa=pa;self.raw=raw;self.Fraw=Fraw;self.rawmm=np.c_[-(raw[:,0]+14),1.7/S+raw[:,2]-1341,raw[:,1]+72+.08/S];self.W=weight(c,X);self.basePos=base_at(c,X);self.rawMesh=nd.Mesh(self.rawmm,Fraw)
  self.samples=np.r_[self.rawmm,self.rawmm[Fraw].mean(1)];self.sampleW=weight(c,self.samples);self.sampleBase=base_at(c,self.samples)
  self.bin=np.floor(self.samples/3).astype(int)
  self.fa=G/(k+'-joint-faces.u32');F.astype('<u4').tofile(self.fa)
 @lru_cache(None)
 def orig(self,i):
  a,b,c=map(lambda x:FR.from_float(float(x)),self.raw[i]);scale=FR(111,20000);return (-(a+14)*scale,FR(17,10)+(c-1341)*scale,(b+72)*scale+FR(2,25))
 def update(self,Y):
  self.Y=self.basePos+self.W@(Y[self.c]-base[self.c]);self.vp=G/(self.k+'-joint-posed.f64');(self.Y*S).astype('<f8').tofile(self.vp);self.world=self.Y*S
 def posedQ(self,i):return tuple(FR.from_float(float(x))for x in self.world[i])
CP=D/'shared-midpost-canonical-partition-h6-p000';CS='shared-midpost-canonical-partition2100';ca=np.load(CP/(CS+'.npz'));cr=json.load(open(CP/(CS+'.json')));assert H(ca['faces'].tobytes())==cr['facesSHA']and H(ca['parent'].tobytes())==cr['parentsSHA']and cr['closedEdgeIncidence2']and cr['exactAreaConservedAllNondegenerateCutParents'];cx=ca['source'].astype(float)/S;cf=ca['faces'];cp=ca['parent'];ranges=json.load(open(D/'shared-midpost-canonical2100/manifest.json'))['ranges'];surfaces=[]
for rg in ranges:
 k=rg['id'];sel=(cp>=rg['faceStart'])&(cp<rg['faceEnd']);ff=cf[sel];ids=np.union1d(np.arange(rg['vertexStart'],rg['vertexEnd']),np.unique(ff));F0=np.searchsorted(ids,ff).astype('<u4');raw=np.fromfile(A/f'{k}-rawAtlas.bin','<f8').reshape(-1,3);Fraw=np.fromfile(A/f'{k}-faces.bin','<u4').reshape(-1,3);surfaces.append(Surface(k,0,cx[ids],F0,(cp[sel]-rg['faceStart']).astype(int),raw,Fraw))
P=Path('../grid1830/serratus');C=Path('../grid1830/serratus-localh3-source1830');z=np.load(C/'source.npz');q=json.load(open(C/'receipt.json'));sc=z['sourceMm'];sf=z['faces'];pa=z['parents'];raw=np.fromfile(P/'rawAtlas.bin','<f8').reshape(-1,3);Fraw=np.fromfile(P/'faces.bin','<u4').reshape(-1,3);assert len(sc)==354383 and len(sf)==708766 and H(sc.tobytes())==q['sourceMmSHA'] and H(sf.tobytes())==q['facesSHA'] and H(pa.tobytes())==q['parentsSHA'];assert q['allAreaConservedExact']and q['allEdgeIncidence2'];surfaces.append(Surface('v58Serratus',1,sc,sf,pa,raw,Fraw))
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
 hits={};unc=0;allChild=[]
 for i,j in pairs:
  i,j=int(i),int(j);cls=classifyQ([av(int(t))for t in a.F[i]],[bv(int(t))for t in F[j]])[0]
  if cls=='separated':continue
  if cls=='degenerate':unc+=1;continue
  pa,pb=int(a.pa[i]),int(parentB[j]);cl=orig(pa,pb)
  if cl=='degenerate':unc+=1;continue
  if cl!='separated':continue
  allChild.append([i,j,pa,pb])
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
  wa=global_W(a.c,weight(a.c,A0));wb=global_W(b.c,weight(b.c,B0))if joint else None
  Apos=a.Y[a.F[i]]
  if joint:
   ii,jj=np.indices((3,3));ii=ii.ravel();jj=jj.ravel();W=wa[ii]-wb[jj];rhs=(Bpos[jj]-Apos[ii])@axis-.05
  else:W=wa;rhs=float((Bpos@axis).min()-.05)-Apos@axis
  guides.append((svector(W,np.repeat(axis[None],len(rhs),axis=0)),rhs,joint))
 return dict(A=a.k,B=k,count=len(hits),unresolved=unc,guides=len(guides),parentPairs=[list(v)for v in sorted(hits)],childPairs=allChild),guides
def contacts(Y,makeguides=True):
 for a in surfaces:a.update(Y)
 rows=[];guides=[]
 for a in surfaces[:2]:
  q,r=exact_pairs(a,surfaces[2],True,makeguides);rows.append(q);guides+=r
 for a in surfaces:
  for b in stock:
   q,r=exact_pairs(a,(b,),False,False);rows.append(q);guides+=r
 return rows,guides
# Conservative near-pair guard: protect every currently separated triangle
# in the movement-padded candidate superset, including source-existing ones.
# Never accept a numerical SAT guard in lieu of the exact final census.
def sat_batch(A,B):
 ea=A[:,[1,2,0]]-A;eb=B[:,[1,2,0]]-B;na=np.cross(ea[:,0],ea[:,1]);nb=np.cross(eb[:,0],eb[:,1]);ax=np.concatenate([na[:,None],nb[:,None],np.cross(ea[:,:,None],eb[:,None]).reshape(-1,9,3),np.cross(na[:,None],ea),np.cross(nb[:,None],eb)],axis=1)
 L=np.linalg.norm(ax,axis=2);valid=L>1e-12;ax/=np.maximum(L[:,:,None],1e-20);a=np.einsum('nvc,nkc->nvk',A,ax);b=np.einsum('nvc,nkc->nvk',B,ax);g=np.where(np.c_[valid,valid],np.c_[b.min(1)-a.max(1),a.min(1)-b.max(1)],-np.inf);idx=g.argmax(1);rr=np.arange(len(A));sg=np.where(idx<ax.shape[1],1.,-1.);direction=ax[rr,idx%ax.shape[1]]*sg[:,None];return g[rr,idx],direction
def active_support(guides,rings=1):
 m=vstack([q[0]for q in guides],format='csr');supp=np.unique(m.indices//3);active=[]
 for c in charts:
  i0=supp[(supp>=offset[c.c])&(supp<offset[c.c+1])]-offset[c.c];sel=set(i0.tolist());front=set(sel)
  for _ in range(rings):
   nxt=set()
   for i in front:
    for ax in range(3):
     for sg in [-1,1]:
      v=c.coord[i].copy();v[ax]+=sg
      if (v>=0).all()and(v<c.n).all():nxt.add(np.ravel_multi_index(v,tuple(c.n)))
   front=nxt-sel;sel|=nxt
  active.append(np.setdiff1d(np.array(sorted(sel)),c.fixed))
 return active
def active_cols(active):
 return np.concatenate([(offset[c.c]+a)[:,None]*3+np.arange(3)for c,a in zip(charts,active)]).ravel()
def affected(surface,active):
 sel=np.zeros(charts[surface.c].N,bool);sel[active[surface.c]]=True;W=surface.W;mv=np.asarray(abs(W[:,sel]).sum(1)).ravel()>1e-14;return np.flatnonzero(mv[surface.F].any(1))
def guarded_pairs(A,B,active,trust,cols,baseline):
 a=A;b=B;joint=not isinstance(b,str)
 if joint:
  name=b.k;F=b.F;X=b.Y;vp=b.vp;fp=b.fa;pa=b.pa;rawF=b.Fraw;awB=global_W(b.c,b.W);sourceB=b.orig
  movB=affected(b,active)
 else:
  name=b;src,F,world,fp,vp=stock[b];X=world.astype(float)/S;pa=np.arange(len(F));rawF=F;awB=None;movB=np.empty(0,int)
  @lru_cache(None)
  def sourceB(i):return tuple(FR.from_float(float(x))for x in src[i])
 movA=affected(a,active)
 if not len(movA)and not len(movB):return csr_matrix((0,len(cols))),np.empty(0),np.empty(0,int),dict(A=a.k,B=name,near=0,rows=0,ambiguous=0)
 # Both surfaces can move by trust per coordinate; use sum bound.
 margin=(2 if joint else 1)*trust*S
 def query(surface,idx,otherVp,otherFp,otherNative):
  if not len(idx):return np.empty((0,2),int)
  f=G/'near-moving.u32';out=G/'near-pairs.u32';surface.F[idx].astype('<u4').tofile(f);vp0=('f64:' if otherNative else '')+str(otherVp);q=json.loads(subprocess.check_output(['../contact1000/near-triangle-guard1600',str(surface.vp),str(f),vp0,str(otherFp),str(out),str(margin)],text=True));pairs=np.fromfile(out,'<u4').reshape(-1,2);out.unlink();assert len(pairs)==q['exactCandidates'];return np.c_[idx[pairs[:,0]],pairs[:,1]].astype(int)
 p=query(a,movA,vp,fp,joint)
 if joint and len(movB):p=np.unique(np.r_[p,query(b,movB,a.vp,a.fa,True)[:,::-1]],axis=0)
 awA=global_W(a.c,a.W);rows=[];rhs=[];amb=0;freeze=set();guarded=0;positive=0;near0=len(p)
 @lru_cache(None)
 def source_sep(i,j):
  return classifyQ([a.orig(int(x))for x in a.Fraw[i]],[sourceB(int(x))for x in rawF[j]])[0]=='separated'
 for st in range(0,len(p),10000):
  pp=p[st:st+10000];Ai=a.F[pp[:,0]];Bi=F[pp[:,1]];AA=a.Y[Ai];BB=X[Bi];gap,axis=sat_batch(AA,BB);pos=gap>1e-8
  if joint and EXEMPT_TARGET is not None:
   selected=(a.pa[pp[:,0]]==EXEMPT_TARGET[0])&(b.pa[pp[:,1]]==EXEMPT_TARGET[1]);pos&=~selected
  positive+=int(pos.sum())
  # If current SAT has no reliable separating axis but exact baseline
  # identifies no intersecting original-separated parent, freeze active
  # support conservatively for numerical ambiguity (source-existing not new).
  for n0 in np.flatnonzero(~pos):
   key=(int(a.pa[pp[n0,0]]),int(pa[pp[n0,1]]))
   if key in baseline:continue
   if not source_sep(*key):continue
   amb+=1;ns=np.unique(awA[Ai[n0]].indices)
   if joint:ns=np.unique(np.r_[ns,awB[Bi[n0]].indices])
   freeze.update(ns.tolist())
  if not pos.any():continue
  Ai=Ai[pos];Bi=Bi[pos];AA=AA[pos];BB=BB[pos];ax=axis[pos];g=gap[pos];margin0=np.minimum(.025,.25*g);touch=np.zeros(len(Ai),bool)
  for i in range(3):
   for j in (range(3) if joint else [-1]):
    W=awA[Ai[:,i]]-(awB[Bi[:,j]] if joint else csr_matrix((len(Ai),N)))
    b0=((BB[:,j]-AA[:,i])*ax).sum(1)-margin0 if joint else np.einsum('nvc,nc->nv',BB-AA[:,i,None],ax).min(1)-margin0
    assert b0.min(initial=0)>-1e-8
    M=svector(W,ax)[:,cols];sel=np.asarray(abs(M).sum(1)).ravel()*trust>b0+1e-10
    if sel.any():rows.append(M[sel]);rhs.append(np.maximum(b0[sel],0));touch|=sel
  guarded+=int(touch.sum())
 M=vstack(rows,format='csr')if rows else csr_matrix((0,len(cols)));b0=np.concatenate(rhs)if rhs else np.empty(0)
 print('near guard',a.k,name,'pairs',near0,'separated',positive,'hardRows',M.shape[0],'ambiguous',amb,flush=True)
 return M,b0,np.array(sorted(freeze),int),dict(A=a.k,B=name,near=near0,separated=positive,guarded=guarded,rows=M.shape[0],ambiguous=amb)
def near_guards(active,trust,cols,cr):
 lookup={(q['A'],q['B']):set(map(tuple,q.get('parentPairs',[])))for q in cr};M=[];rhs=[];freeze=[];reports=[]
 for a in surfaces[:2]:
  q,b,f,r=guarded_pairs(a,surfaces[2],active,trust,cols,lookup[(a.k,surfaces[2].k)]);M.append(q);rhs.append(b);freeze.extend(f);reports.append(r)
 for a in surfaces:
  for b in stock:
   q,v,f,r=guarded_pairs(a,b,active,trust,cols,lookup[(a.k,b)]);M.append(q);rhs.append(v);freeze.extend(f);reports.append(r)
 return vstack(M,format='csr'),np.concatenate(rhs),np.unique(freeze).astype(int),reports
# Stable forward and reciprocal bone witness identities within a conservative
# affected-surface box. Original reserve is measured from the same source
# point. Full surface/clinical release remains independent.
ix={x['id']:x for x in json.load(open('research/20261231-0330/atlas-receipt0330.json'))['verified']};html=Path('index.html').read_text();mm=json.loads(re.search(r'const V57_MANIFEST=Object.freeze\((\[.*?\])\);',html).group(1));bn={'scapula':'FMA13395.stl','humerus':'FMA23130.stl','clavicle':'FMA13322.stl'};bn.update({x['id']:x['file']for x in mm});assert len(bn)==82
def samples(V,F):
 I=np.unique(F);E=np.unique(np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);return np.r_[V[I],V[E].mean(1),V[F].mean(1)]
def bbox(X,lo,hi,pad=0):return ((X>=lo-pad)&(X<=hi+pad)).all(1)
def reserve(M,X,V):
 d=np.zeros(len(X));u=np.zeros(len(X),bool);sel=bbox(X,V.min(0),V.max(0),1.)
 if sel.any():
  q,_,_,f,_=M.query(X[sel],threads=3);d[sel]=np.maximum(-q,0);u[sel]=(f!=0)&(abs(q)>1e-6)
 return d,u
def bones_load():
 B=[]
 for k,fn in bn.items():
  path=Path('/tmp/atlas0530')/fn;assert H(path.read_bytes())==ix[path.stem]['sha256'];rd=vtk.vtkSTLReader();rd.SetFileName(str(path));rd.Update();o=rd.GetOutput();v=vtk_to_numpy(o.GetPoints().GetData()).astype(float);V=np.c_[-(v[:,0]+14),1.7/S+v[:,2]-1341,v[:,1]+72+.08/S];F=vtk_to_numpy(o.GetPolys().GetConnectivityArray()).reshape(-1,3).astype('<u4');assert vtk.vtkSelectEnclosedPoints.IsSurfaceClosed(o)
  q=rig.get(k);rot=Rotation.from_quat(q['q'])if q else Rotation.identity();bp=np.asarray(q['p'])/S if q else np.zeros(3);br=np.asarray(q['rest'])/S if q else np.zeros(3);Z=rot.apply(V-br)+bp;B.append(dict(name=k,V=V,F=F,rot=rot,bp=bp,br=br,Z=Z,mesh=None))
 return B
class BoneData:
 def __init__(self,active,trust,cols):
  self.probes=[];self.B=bones_load();self.hard=[];self.hr=[];self.soft=[];self.sr=[];self.freeze=[];self.summary=[]
  for a in surfaces:
   af=affected(a,active)
   if not len(af):continue
   tri=a.F[af];X=samples(a.X,tri);W=weight(a.c,X);baseP=base_at(a.c,X);lo=baseP.min(0);hi=baseP.max(0);pad=np.sqrt(3)*trust+.25;count=0
   # Stable subset of affected child vertices, all edge midpoints, centroids.
   near=[b for b in self.B if (b['Z'].max(0)>=lo-pad).all()and(b['Z'].min(0)<=hi+pad).all()]
   with nd.Mesh(a.Y,a.F)as M:
    for b in near:
     V,F,Z,rot,bp,br=[b[k]for k in ['V','F','Z','rot','bp','br']]
     with nd.Mesh(V,F)as bm:
      P=rot.inv().apply(baseP-bp)+br;idx=np.flatnonzero(bbox(P,V.min(0),V.max(0),pad))
      if len(idx):
       ds,us=reserve(bm,X[idx],V);d,fi,bc,fl,_=bm.query(P[idx],threads=3);bad=((fl!=0)&(abs(d)>1e-6))|us;pt=np.einsum('ij,ijk->ik',bc,V[F[fi]]);v=P[idx]-pt;L=np.linalg.norm(v,axis=1);g=rot.apply(v/np.maximum(L[:,None],1e-20))*np.sign(d)[:,None]
       self.add(a,b,'forward',X[idx],W[idx],baseP[idx],None,ds,d,bad,g,L,trust,cols)
       self.probes.append(dict(a=a,b=b,direction='forward',X=X[idx],W=W[idx],P=baseP[idx],Q=None,res=ds,before=d,bad=bad))
     ff=F[((Z[F].min(1)<=hi+pad)&(Z[F].max(1)>=lo-pad)).all(1)]
     if not len(ff):continue
     Q0=samples(Z,ff);QS=samples(V,ff);sel=bbox(Q0,lo,hi,pad);Q0=Q0[sel];QS=QS[sel]
     if not len(Q0):continue
     rs,us=reserve(a.rawMesh,QS,a.rawmm);d,fi,bc,fl,_=M.query(Q0,threads=3);bad=((fl!=0)&(abs(d)>1e-6))|us;src=np.einsum('ij,ijk->ik',bc,a.X[a.F[fi]]);pt=np.einsum('ij,ijk->ik',bc,a.Y[a.F[fi]]);v=Q0-pt;L=np.linalg.norm(v,axis=1);g=v/np.maximum(L[:,None],1e-20)*np.sign(d)[:,None]
     self.add(a,b,'reciprocal',src,weight(a.c,src),None,Q0,rs,d,bad,g,L,trust,cols)
     self.probes.append(dict(a=a,b=b,direction='reciprocal',X=None,W=None,P=None,Q=Q0,res=rs,before=d,bad=bad))
   print('local bone stable samples',a.k,'affectedFaces',len(af),'samples',len(X),'nearBones',len(near),flush=True)
  self.M=vstack(self.hard,format='csr')if self.hard else csr_matrix((0,len(cols)));self.b=np.concatenate(self.hr)if self.hr else np.empty(0);self.Ms=vstack(self.soft,format='csr')if self.soft else csr_matrix((0,len(cols)));self.bs=np.concatenate(self.sr)if self.sr else np.empty(0);self.freeze=np.unique(self.freeze).astype(int)
 def add(self,a,b,dir,X,W,P,Q,res,d,bad,g,L,trust,cols):
  # Correct sign for signed distance derivative wrt muscle displacement.
  ax=-g if dir=='forward' else g;globalW=global_W(a.c,W);M=svector(globalW,ax)[:,cols];rhs=d+res+.1;ex=np.maximum(-d,0)-res;adverse=ex>.1
  bad|=(L<1e-10)&(d<.15)
  if bad.any():self.freeze.extend(np.unique(globalW[bad].indices).tolist())
  # For adverse existing witnesses: hard first-order no extra depth;
  # separate soft pressure toward threshold. For passing witnesses protect
  # the original source reserve plus unchanged 0.1mm limit.
  hard=np.where(adverse,0.,np.maximum(rhs,0));norm=np.asarray(abs(M).sum(1)).ravel();sel=(~bad)&(norm*trust>hard+1e-10)
  if sel.any():self.hard.append(M[sel]);self.hr.append(hard[sel])
  # dedup adverse soft guides by local source bin (hard guards remain all).
  seen={};bins=np.floor(X/2).astype(int)
  for i in np.flatnonzero(adverse&(~bad)&(norm>1e-14)):
   key=tuple(bins[i]);j=seen.get(key)
   if j is None or ex[i]>ex[j]:seen[key]=i
  jj=np.array(list(seen.values()),int)
  if len(jj):self.soft.append(M[jj]);self.sr.append(rhs[jj])
  self.summary.append(dict(muscle=a.k,bone=b['name'],direction=dir,samples=len(d),baselineAdverse=int(adverse.sum()),uncertain=int(bad.sum()),hardRows=int(sel.sum()),softGuides=len(jj)))
 def evaluate(self,Y):
  rows=[]
  for a in surfaces:
   with nd.Mesh(a.basePos+a.W@(Y[a.c]-base[a.c]),a.F)as M:
    for q in self.probes:
     if q['a'] is not a:continue
     b=q['b'];res=q['res'];old=np.maximum(-q['before'],0)-res
     if q['direction']=='forward':
      P=q['P']+q['W']@(Y[a.c]-base[a.c]);Z=b['rot'].inv().apply(P-b['bp'])+b['br']
      with nd.Mesh(b['V'],b['F'])as bm:d,_,_,fl,_=bm.query(Z,threads=3)
     else:d,_,_,fl,_=M.query(q['Q'],threads=3)
     bad=((fl!=0)&(abs(d)>1e-6))|q['bad'];new=np.maximum(-d,0)-res
     rows.append(dict(muscle=a.k,bone=b['name'],direction=q['direction'],samples=len(old),before=int((old>.1).sum()),after=int((new>.1).sum()),newAdverse=int(((old<=.1)&(new>.1)).sum()),existingWorsenedP005=int(((old>.1)&(new>old+.005)).sum()),uncertain=int(bad.sum()),maxNewExtra=float(new.max(initial=0))))
  return rows
def material_matrix(c,Y,active,trust):
 global T;T=c.T;mark=np.zeros(c.N,bool);mark[active]=True;loc=np.full(c.N,-1,int);loc[active]=np.arange(len(active));aff=np.flatnonzero(mark[c.ia].any(1)|mark[c.ib].any(1));vals,GJ=scalar(J(Y,c.ia[aff],c.ib[aff],c.h),True);aa=loc[c.ia[aff]];bb=loc[c.ib[aff]];cg=GJ.transpose(0,1,3,2).reshape(-1,9)/c.h;ca=np.repeat((aa[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);cb=np.repeat((bb[:,:,None]*3+np.arange(3)).reshape(-1,9)[:,None,:],7,axis=1).reshape(-1,9);la=np.broadcast_to((aa>=0)[:,None,:,None],(len(aa),7,3,3)).reshape(-1,9);lb=np.broadcast_to((bb>=0)[:,None,:,None],(len(bb),7,3,3)).reshape(-1,9);rv=np.repeat(np.arange(len(aff)*7),9);M=coo_matrix((np.r_[cg[la],-cg[lb]],(np.r_[rv[la.ravel()],rv[lb.ravel()]],np.r_[ca[la],cb[lb]])),shape=(len(aff)*7,3*len(active))).tocsr();b=(vals-lim).ravel();req=c.req[aff].ravel();assert b[req].min(initial=0)>-1e-8;b=np.maximum(b,0);b-=np.minimum(.00005,b*.4);sel=req&(b<np.asarray(abs(M).sum(1)).ravel()*trust+1e-9);return M[sel],b[sel]
def smooth_matrix(c,active,trust):
 loc=np.full(c.N,-1,int);loc[active]=np.arange(len(active));rr=[];cc=[];vv=[];bb=[]
 for i in active:
  for ax in range(3):
   for sg in [-1,1]:
    v=c.coord[i].copy();v[ax]+=sg
    if (v<0).any()or(v>=c.n).any():continue
    j=np.ravel_multi_index(v,tuple(c.n))
    if loc[j]>=0 and j<i:continue
    for k in range(3):
     for sg0 in [-1,1]:
      rr.append(len(bb));cc.append(3*loc[i]+k);vv.append(sg0)
      if loc[j]>=0:rr.append(len(bb));cc.append(3*loc[j]+k);vv.append(-sg0)
      bb.append(trust*.5)
 return coo_matrix((vv,(rr,cc)),shape=(len(bb),3*len(active))).tocsr(),np.array(bb)
# Native source-linked numeric silhouette reference, not actual new render.
gg=json.load(gzip.open('research/20270101-1100/posterior-native-contour-guides1100.json.gz'));visual=[]
for k in ['v60DeltMid','v60DeltPost']:
 d={}
 for q in gg:
  if q['muscle']!=k:continue
  key=tuple(np.floor(np.asarray(q['sourceMm'])/2).astype(int))
  if key not in d or q['stockSilhouetteDistancePx']>d[key]['stockSilhouetteDistancePx']:d[key]=q
 visual+=list(d.values())
GX=np.array([q['sourceMm']for q in visual]);GT=np.array([q['sameRawBaryStockMm']for q in visual]);GW=charts[0].W(GX);gm=np.minimum(35,np.array([q['stockSilhouetteDistancePx']for q in visual]));gm/=gm.sum()
def contour(Y):
 v=GW@Y[0]-GT;return float(np.sqrt(np.sum(gm*np.sum(v*v,axis=1))))
def contour_planes(Y,cols,trust):
 P=GW@Y[0];d=GT-P;L=np.linalg.norm(d,axis=1);M=svector(global_W(0,GW),-d/np.maximum(L[:,None],1e-20))[:,cols];sel=(L>.1)&(np.asarray(abs(M).sum(1)).ravel()>1e-14);return M[sel],-np.minimum(L[sel],trust*.25)
def solve(Y,guides,active,trust,cols,near,bone):
 from scipy.sparse import block_diag
 MG,gb,fg,grec=near;MM=[];bM=[];MS=[];bS=[]
 for c,y,ac in zip(charts,Y,active):
  m,b=material_matrix(c,y,ac,trust);MM.append(m);bM.append(b);m,b=smooth_matrix(c,ac,trust);MS.append(m);bS.append(b)
 MM=block_diag(MM,format='csr');MS=block_diag(MS,format='csr');bM=np.concatenate(bM);bS=np.concatenate(bS)
 mats=[q[0][:,cols]for q in guides];bs=[q[1]for q in guides];ng=len(mats);MI=vstack(mats,format='csr');bI=np.concatenate(bs);nb=bone.Ms.shape[0];MC,bC=contour_planes(Y,cols,trust);nc=len(bC);ns=ng+nb+nc;nv=len(cols)
 Z=lambda m,n:csr_matrix((m,n));I=eye(nv,format='csr')
 SI=coo_matrix((-np.ones(len(bI)),(np.arange(len(bI)),np.repeat(np.arange(ng),[x.shape[0]for x in mats]))),shape=(len(bI),ns)).tocsr()
 SB=coo_matrix((-np.ones(nb),(np.arange(nb),ng+np.arange(nb))),shape=(nb,ns)).tocsr();SC=coo_matrix((-np.ones(nc),(np.arange(nc),ng+nb+np.arange(nc))),shape=(nc,ns)).tocsr()
 # A full 2.9-million-row LP is wasteful; use deterministic cutting
 # planes and check the entire withheld near guard set before *any* step.
 hard=[MM,MS,bone.M];rh=[bM,bS,bone.b]
 M0=vstack([*[hstack([m,Z(m.shape[0],nv+ns)])for m in hard],hstack([MI,Z(len(bI),nv),SI]),hstack([bone.Ms,Z(nb,nv),SB]),hstack([MC,Z(nc,nv),SC]),hstack([I,-I,Z(nv,ns)]),hstack([-I,-I,Z(nv,ns)])],format='csr');rhs0=np.r_[*rh,bI,bone.bs,bC,np.zeros(2*nv)]
 freeze=np.union1d(fg,bone.freeze);bound=[(0.,0.)if i in freeze else(-trust,trust)for i in cols//3]+[(0,trust)]*nv+[(0,None)]*ns
 groupWeights=np.array([q[3]for q in guides]);objective=np.r_[np.zeros(nv),np.full(nv,.001),groupWeights,np.full(nb,.001),np.full(nc,.015)]
 # Initial rows closest to their worst permitted step, then add violated
 # rows. All omitted inequalities are still checked on the full matrix.
 capacity=np.asarray(abs(MG).sum(1)).ravel()*trust;ratio=gb/np.maximum(capacity,1e-20);k=min(1800,len(gb));sel=np.unique(np.argpartition(ratio,k-1)[:k])if k else np.empty(0,int);hist=[];best=None
 def rank(x):
  # Full objective including required group slack at the scaled step.
  ci=np.maximum(MI@x-bI,0);offsets=np.r_[0,np.cumsum([m.shape[0]for m in mats])];cs=np.array([ci[offsets[i]:offsets[i+1]].max(initial=0)for i in range(ng)])
  bs=np.maximum(bone.Ms@x-bone.bs,0);vs=np.maximum(MC@x-bC,0);score=.001*np.abs(x).sum()+groupWeights@cs+.001*bs.sum()+.015*vs.sum()
  return score,float(cs.sum()),float(bs.sum()),float(vs.sum()),cs.tolist()
 for it in range(1,17):
  MM0=vstack([M0,hstack([MG[sel],Z(len(sel),nv+ns)])],format='csr');rr=np.r_[rhs0,gb[sel]]
  ans=linprog(objective,A_ub=MM0,b_ub=rr,bounds=bound,method='highs-ipm',options={'time_limit':40})
  if not ans.success:
   hist.append(dict(iteration=it,subsetRows=len(sel),solver=ans.message));break
  x=ans.x[:nv];pred=MG@x;viol=pred-gb;bad=np.flatnonzero(viol>1e-8);a=1.
  if len(bad):a=max(0.,min(1.,float(np.min(gb[bad]/pred[bad]))*.995))
  y=x*a;vmax=float((MG@y-gb).max(initial=0));r=rank(y);hist.append(dict(iteration=it,subsetRows=len(sel),remainingViolations=len(bad),maxWithheldViolationMm=float(viol.max(initial=0)),fullyCheckedScale=a,scaledMaxGuardResidualMm=vmax,scaledObjective=r[0]))
  print('cut plane',it,'rows',len(sel),'violations',len(bad),'max',round(float(viol.max(initial=0)),6),'scale',round(a,5),'score',round(r[0],5),flush=True)
  if vmax<=1e-8 and(best is None or r[0]<best[0][0]):best=(r,y.copy(),a)
  if not len(bad):break
  pick=bad[np.argpartition(viol[bad],-min(2200,len(bad)))[-min(2200,len(bad)):]];sel=np.union1d(sel,pick)
 meta=dict(success=best is not None,activeNodes=[len(a)for a in active],freezeActiveNodes=int(np.isin(cols[::3]//3,freeze).sum()),jointGuides=ng,nearHardRows=MG.shape[0],boneHardRows=bone.M.shape[0],boneSoftGuides=nb,contourGuides=nc,cutPlaneHistory=hist,allNearGuardRowsIndependentCheck=True,jointInitiallyRequiredSlack=float(sum(max(0.,-float(b.min()))for b in bs)))
 if best is None:return None,meta
 r,x,scale=best;meta.update(jointSlack=r[1],boneSlack=r[2],contourSlack=r[3],parentGroupSlacks=r[4],clearedLinearGroups=sum(v<1e-7 for v in r[4]),objective=r[0],maxNodeComponentShiftMm=float(np.abs(x).max(initial=0)),fullNearGuardMaxResidualMm=float((MG@x-gb).max(initial=0)),chosenFullGuardScale=scale)
 D=np.zeros((N,3));D.ravel()[cols]=x;return [D[offset[c.c]:offset[c.c+1]]for c in charts],meta
def summarize(rows):
 return dict(joint=sum(q['count']for q in rows if q['B']=='v58Serratus'),other=sum(q['count']for q in rows if q['B']!='v58Serratus'),unresolved=sum(q['unresolved']for q in rows))
def diff(a,b):
 old={(q['A'],q['B']):set(map(tuple,q.get('parentPairs',[])))for q in a};rows=[]
 for q in b:
  k=(q['A'],q['B']);x=old[k];y=set(map(tuple,q.get('parentPairs',[])));rows.append(dict(A=k[0],B=k[1],before=len(x),after=len(y),added=len(y-x),removed=len(x-y),retained=len(x&y),unresolved=q['unresolved']))
 return dict(rows=rows,added=sum(q['added']for q in rows),removed=sum(q['removed']for q in rows),unresolved=sum(q['unresolved']for q in rows),jointAdded=sum(q['added']for q in rows if q['B']=='v58Serratus'),jointRemoved=sum(q['removed']for q in rows if q['B']=='v58Serratus'))
def bone_summary(rows):
 return {k:sum(q[k]for q in rows)for k in ['samples','before','after','newAdverse','existingWorsenedP005','uncertain']}
def save_candidate(Y,tag):
 # Exact boundary integers kept verbatim; free nodes use the independent
 # finite binary64 trial. All fixed owner nodes preserve the ORIGINAL
 # mathematical prolongation. Audit exact integer field separately.
 from fractions import Fraction as Q
 d=np.load(G/'deltoid-fresh1351900.npz');x={k:d[k]for k in d.files};x['field']=Y[0];np.savez_compressed(G/(tag+'-deltoid.npz'),**x)
 p=G/'serratus-localh3-fresh1900-integers.json';z=json.load(open(p));den=z['den'];old=[[Q(v,den)for v in a]for a in z['I']];fixed=set(charts[1].fixed.tolist());exact=[old[i]if i in fixed else [Q(float(v))for v in Y[1][i]]for i in range(len(Y[1]))];den=max(v.denominator for a in exact for v in a);ints=[[int(v*den)for v in a]for a in exact];q=G/(tag+'-fine-integers.json');q.write_text(json.dumps(dict(den=den,I=ints),separators=(',',':')));np.savez_compressed(G/(tag+'-fine-meta.npz'),lo=charts[1].lo,n=charts[1].n,step=charts[1].h,field=Y[1],referenceRotation=np.eye(3),fixed=charts[1].fixed)
 return dict(tag=tag,deltoidFieldSHA=H(Y[0].tobytes()),fineFieldSHA=H(Y[1].tobytes()),fineIntegerSHA=H(q.read_bytes()))
def joint_targets(needMax=.25,kmax=12):
 a=surfaces[1];b=surfaces[2]
 # Complete current source-separated child contact groups. Exact source
 # rational classifiers, current binary64 triangles only for diagnostic;
 # future split-encoded comparison independent.
 p=G/'target-pairs.u32';z=json.loads(subprocess.check_output(['../contact1000/strict-triangle-f641600',str(a.vp),str(a.fa),str(b.vp),str(b.fa),str(p)],text=True));pairs=np.fromfile(p,'<u4').reshape(-1,2);p.unlink();assert len(pairs)==z['exactCandidates']
 @lru_cache(None)
 def av(i):return a.posedQ(i)
 @lru_cache(None)
 def bv(i):return b.posedQ(i)
 @lru_cache(None)
 def orig(i,j):return classifyQ([a.orig(int(v))for v in a.Fraw[i]],[b.orig(int(v))for v in b.Fraw[j]])[0]
 hits={}
 for i,j in pairs:
  i,j=int(i),int(j);cl=classifyQ([av(int(v))for v in a.F[i]],[bv(int(v))for v in b.F[j]])[0]
  if cl=='separated':continue
  assert cl!='degenerate';pa,pb=int(a.pa[i]),int(b.pa[j]);cl=orig(pa,pb)
  if cl!='separated':continue
  A=a.Y[a.F[i]];B=b.Y[b.F[j]];g,axis=sat(A,B);hits.setdefault((pa,pb),[]).append((i,j,float(g),axis))
 # Prior exact parent set must reproduce. For shallow targets, require
 # free support on at least one vertex of *every* current child pair on
 # the remeshed serratus side, so refinement actually participates.
 info=[];groups={}
 for key,rs in hits.items():
  ids=np.array([[x[0],x[1]]for x in rs]);aa=a.F[ids[:,0]];bb=b.F[ids[:,1]]
  wa=np.asarray(abs(a.W[aa.ravel()][:,np.setdiff1d(np.arange(charts[0].N),charts[0].fixed)]).sum(1)).ravel().reshape(-1,3)
  wb=np.asarray(abs(b.W[bb.ravel()][:,np.setdiff1d(np.arange(charts[1].N),charts[1].fixed)]).sum(1)).ravel().reshape(-1,3)
  score=max(.003-x[2]for x in rs);v=dict(parentA=key[0],parentB=key[1],children=len(rs),maxRequiredMm=score,minFreeA=float(wa.max(1).min()),minFreeB=float(wb.max(1).min()),meanFreeB=float(wb.mean()))
  info.append(v);groups[key]=v
 # Accurate shallow parent selection, not spatial-bin grouping; keep
 # small patch, preserving identities of every other represented pair.
 good=[q for q in info if q['maxRequiredMm']<=needMax and q['minFreeB']>.02 and q['minFreeA']>.02]
 good.sort(key=lambda q:(q['maxRequiredMm'],q['children'],-q['meanFreeB']))
 chosen=good[:kmax];glist=[]
 for q in chosen:
  key=(q['parentA'],q['parentB']);rs=hits[key];M=[];rhs=[]
  for i,j,g,axis in rs:
   wa=global_W(a.c,a.W[a.F[i]]);wb=global_W(b.c,b.W[b.F[j]]);ii,jj=np.indices((3,3));ii=ii.ravel();jj=jj.ravel();W=wa[ii]-wb[jj];delta=b.Y[b.F[j]][jj]-a.Y[a.F[i]][ii];r=delta@axis-.003;M.append(svector(W,np.repeat(axis[None],9,axis=0)));rhs.append(r)
  weight0=float(np.clip(.08/max(q['maxRequiredMm'],.003),1,25));q['priority']=weight0;glist.append((vstack(M,format='csr'),np.concatenate(rhs),True,weight0))
 report=dict(allExactJointParents=len(hits),allJointChildContacts=sum(len(v)for v in hits.values()),allGroupInfo=info,eligible=len(good),chosen=chosen,clearanceMarginMm=.003);(G/'joint-target-selection1900.json').write_text(json.dumps(report,indent=2)+'\n');print('targets',len(hits),len(good),[(q['parentA'],q['parentB'],q['children'],round(q['maxRequiredMm'],5))for q in chosen],flush=True);return glist,report
EXEMPT_TARGET=None
start=time.time();cr,_=contacts(base,False);summ=summarize(cr);gg,tr=joint_targets(.15,10);target=tr['chosen'][0];EXEMPT_TARGET=(target['parentA'],target['parentB']);active=active_support([gg[0]],rings=1);cols=active_cols(active);trust=.35
initialChild={(q['A'],q['B']):set((int(x[0]),int(x[1]))for x in q.get('childPairs',[]))for q in cr};print('baseline child count',sum(len(v)for v in initialChild.values()),'target',target,'active',[len(v)for v in active],flush=True)
report=dict(scope='Disjunctive baseline separating-axis selection for the few newly contacting children; exact final child identities unchanged as acceptance. Exact child-contact feedback from the immutable fresh baseline. Solve material/owner/local bone constraints, classify ALL actual numerical triangles, add near separating planes only for newly contacting child identities, re-solve from SAME baseline. No failed geometry as seed. Every finite candidate must have zero new source-separated parent AND child contacts and remove selected target, then pass independent exact split encoded checks.',baseSummary=summ,baseChildCount=sum(len(v)for v in initialChild.values()),target=target,baseContourRMS=contour(base),trials=[],releaseReady=False)
out=G/'hybrid-contact-disjunction1900.json';out.write_text(json.dumps(report,indent=2)+'\n')
# Keep all affected stable bone samples, no relaxation of material/owner
# constraints. Diagnostic plane feedback changes constraint identities,
# not the source or acceptance criteria.
bone=BoneData(active,trust,cols);report['boneBaseline']=bone.summary;out.write_text(json.dumps(report,indent=2)+'\n')
surface={a.k:a for a in surfaces};guarded=set();mats=[];rhs=[];freeze=set();won=False
def feedback(co):
 new=[]
 for q in co:
  k=(q['A'],q['B']);old=initialChild[k];now=set((int(x[0]),int(x[1]))for x in q.get('childPairs',[]))
  for i,j in sorted(now-old):new.append((k[0],k[1],i,j))
 return new
def guards_for(new):
 # Return to independently rebuilt origin before deriving separating
 # directions; no newly intersecting geometry enters the next initial state.
 for a in surfaces:a.update(base)
 add=0;amb=0
 for ka,kb,i,j in new:
  key=(ka,kb,i,j)
  if key in guarded:continue
  a=surface[ka];joint=kb in surface;b=surface[kb]if joint else None
  if joint:F=b.F;B=b.Y[b.F[j]];wb=global_W(b.c,b.W[b.F[j]])
  else:src,F,V,_,_=stock[kb];B=V[F[j]].astype(float)/S;wb=None
  A=a.Y[a.F[i]];wa=global_W(a.c,a.W[a.F[i]]);gap,u=sat(A,B)
  if gap<=1e-8:
   # A currently separated exact pair with no robust numerical SAT axis:
   # pin its movable support in this diagnostic, do not accept contact.
   freeze.update(wa.indices.tolist())
   if joint:freeze.update(wb.indices.tolist())
   amb+=1;guarded.add(key);continue
  margin=min(.003,gap*.1)
  if joint:
   ii,jj=np.indices((3,3));ii=ii.ravel();jj=jj.ravel();W=wa[ii]-wb[jj];bb=(B[jj]-A[ii])@u-margin
  else:W=wa;bb=float((B@u).min()-margin)-A@u
  assert bb.min(initial=0)>-1e-8;M=svector(W,np.repeat(u[None],len(bb),axis=0))[:,cols];mats.append(M);rhs.append(np.maximum(bb,0));guarded.add(key);add+=1
 return add,amb
# First unconstrained-near diagnostic (material/owner/bone still HARD).
empty=(csr_matrix((0,len(cols))),np.empty(0),np.empty(0,int),[])
g0=gg[0];g0=(g0[0],g0[1],True,1000.);delta,lp=solve(base,[g0],active,trust,cols,empty,bone);assert delta is not None
Y=[y+d for y,d in zip(base,delta)];assert all(not c.material(y)['bad']for c,y in zip(charts,Y));co,_=contacts(Y,False);new=feedback(co);df=diff(cr,co);report['firstDiagnostic']=dict(LP=lp,contactSummary=summarize(co),parentDiff=df,newChildIDs=[list(x)for x in new]);print('initial feedback identities',new,'parent diff',df['added'],df['removed'],flush=True)
# Store positions of diagnostic trial solely to rank alternative axes;
# no rejected trial is used as the next initial shape.
trial={a.k:a.Y.copy()for a in surfaces}
for a in surfaces:a.update(base)
def candidates(ka,kb,i,j):
 a=surface[ka];joint=kb in surface;b=surface[kb]if joint else None
 A=a.Y[a.F[i]];Ap=trial[ka][a.F[i]];wa=global_W(a.c,a.W[a.F[i]])
 if joint:B=b.Y[b.F[j]];Bp=trial[kb][b.F[j]];wb=global_W(b.c,b.W[b.F[j]])
 else:src,F,V,_,_=stock[kb];B=V[F[j]].astype(float)/S;Bp=B;wb=None
 ea=A[[1,2,0]]-A;eb=B[[1,2,0]]-B;na=np.cross(ea[0],ea[1]);nb=np.cross(eb[0],eb[1]);axes=np.r_[na[None],nb[None],np.cross(ea[:,None],eb[None]).reshape(-1,3),np.cross(na,ea),np.cross(nb,eb)];L=np.linalg.norm(axes,axis=1);axes=axes[L>1e-12]/L[L>1e-12,None];axes=np.r_[axes,-axes]
 opt=[]
 for u in axes:
  gap=float((B@u).min()-(A@u).max())
  if gap<=1e-10:continue
  if any(np.dot(u,v['axis'])>.999999 for v in opt):continue
  pg=float((Bp@u).min()-(Ap@u).max());opt.append(dict(axis=u,gap=gap,predictedGap=pg))
 opt.sort(key=lambda x:-x['predictedGap'])
 # Always include best current gap and highest predicted-gap alternatives.
 if not opt:return []
 best=max(opt,key=lambda x:x['gap']);choices=opt[:4]
 if not any(v is best for v in choices):choices.append(best)
 out=[]
 for q in choices:
  u=q['axis'];# Positive optimization reserve, exact final acceptance separate.
  margin=min(.001,q['gap']*.08)
  if joint:
   ii,jj=np.indices((3,3));ii=ii.ravel();jj=jj.ravel();W=wa[ii]-wb[jj];bb=(B[jj]-A[ii])@u-margin
  else:W=wa;bb=float((B@u).min()-margin)-A@u
  out.append(dict(M=svector(W,np.repeat(u[None],len(bb),axis=0))[:,cols],b=np.maximum(bb,0),axis=u.tolist(),gap=q['gap'],predictedGap=q['predictedGap']))
 return out
options=[candidates(*p)for p in new];report['axisOptions']=[[{k:v for k,v in u.items()if k not in ['M','b']}for u in q]for q in options];out.write_text(json.dumps(report,indent=2)+'\n')
if not all(options)or len(new)>5:
 report['blocked']='too many or no positive baseline axis options; no field saved';out.write_text(json.dumps(report,indent=2)+'\n');print('DONE no axes');sys.exit(0)
combos=list(itertools.product(*[range(len(q))for q in options]));combos.sort(key=lambda z:-sum(options[i][j]['predictedGap']for i,j in enumerate(z)));report['combos']=[];best=[]
for combo in combos[:80]:
 selected=[options[i][j]for i,j in enumerate(combo)];M=vstack([x['M']for x in selected],format='csr');v=np.concatenate([x['b']for x in selected]);dg,meta=solve(base,[g0],active,trust,cols,(M,v,np.empty(0,int),[]),bone);row=dict(combo=combo,LP=meta);report['combos'].append(row)
 if dg is not None:best.append((meta['parentGroupSlacks'][0],combo,dg,meta))
 if len(best)>=3 and sum(x[0]<.003-1e-7 for x in best)>=5:break
 if time.time()-start>280:break
report['bestCombinations']=[dict(slack=x[0],combo=x[1])for x in sorted(best,key=lambda v:v[0])[:10]];out.write_text(json.dumps(report,indent=2)+'\n');print('disjunction best',report['bestCombinations'],flush=True)
won=False;seen=[]
for slack,combo,dg,meta in sorted(best,key=lambda v:v[0])[:8]:
 if slack>=.003-1e-7:break
 # Deduplicate numerically equal finite fields across axis combinations.
 sha=H(np.concatenate(dg).tobytes())
 if sha in seen:continue
 seen.append(sha);Y=[y+d for y,d in zip(base,dg)];mat=[c.material(y)for c,y in zip(charts,Y)];row=dict(combo=combo,material=mat)
 report['trials'].append(row)
 if any(q['bad']or not q['ownerExact']for q in mat):row['rejected']='material';continue
 co,_=contacts(Y,False);df=diff(cr,co);new2=feedback(co);left=EXEMPT_TARGET in set(map(tuple,next(q['parentPairs']for q in co if q['A']=='v60DeltPost'and q['B']=='v58Serratus')));row.update(contactSummary=summarize(co),parentDiff=df,newChildContacts=len(new2),newChildIDs=[list(x)for x in new2],targetStillIntersecting=left,contourRMS=contour(Y));print('disjunction finite',combo,row['contactSummary'],df['added'],df['removed'],'new children',len(new2),'left',left,flush=True);out.write_text(json.dumps(report,indent=2)+'\n')
 if left or new2 or df['added']or df['unresolved']or row['contourRMS']>report['baseContourRMS']+.02:row['rejected']='target not cleared or new exact child/parent';continue
 br=bone.evaluate(Y);bs=bone_summary(br);row.update(boneRows=br,boneSummary=bs);print('disjunction bone',bs,flush=True)
 if bs['newAdverse']or bs['existingWorsenedP005']or bs['uncertain']or bs['after']>bs['before']:row['rejected']='bone';continue
 row['diagnosticCandidate']=save_candidate(Y,'disjunction-'+''.join(map(str,combo)));won=True;break
out.write_text(json.dumps(report,indent=2)+'\n')
for a in surfaces:a.rawMesh.close()
print('DONE disjunction',won,time.time()-start,flush=True)
