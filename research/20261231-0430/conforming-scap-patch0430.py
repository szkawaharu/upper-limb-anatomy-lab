"""Adaptive edge-conforming subdivision of five ORIGINAL source surfaces.
Split selected exact witness parents in dyadic barycentric coordinates,
propagate edge segmentation across every incident face (including original
nonmanifold edges), and fan-transition unsplit neighboring parents.
Prove per-parent exact barycentric oriented coverage and boundary edges.
Original IDs, source positions and candidate positions preserved verbatim.
Research topology, not published or clinically validated."""
from pathlib import Path
from fractions import Fraction
from collections import Counter,defaultdict
import numpy as np,json,hashlib,sys,importlib.util
D=Path('work0400');O=Path('work0430/results');R=Path('/tmp/stock-trap0330/reference');factor=int(sys.argv[1]);tag=f'scapconformpatch{factor}';assert factor in (1,2,4)
sp=importlib.util.spec_from_file_location('common',Path('work0430/combine-scap0430.py'));cm=importlib.util.module_from_spec(sp);sp.loader.exec_module(cm);H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1)
mr=json.load(open(O/'witness-scap0430.json'));assert not mr['unresolved'];target=defaultdict(dict)
for r in mr['minimumResolvedDivisions']:
 k,l,i,j=r['pair'];n=int(r['division'])*factor
 if n<=1:continue
 for key,f in [(k,i),(l,j)]:target[key][f]=max(target[key].get(f,1),n)

# Retarget all five residual parent witnesses; equal levels on the pair.
for q in [(554,3229),(554,3231),(555,3229),(555,3231),(752,3230)]:
 for k0,p0 in zip(('v58RhomboidMinor','v58RhomboidMajor'),q):target[k0][p0]=max(target[k0].get(p0,1),4)
rows=[]
for k in cm.cm.keys5:
 X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float);F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4');P=np.fromfile(D/'results'/f'{k}-scapcurl-guard-6-4-30.f32','<f4').reshape(-1,3);assert len(X)==len(P)
 E0=np.sort(F[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1);pairs=E0.reshape(-1,3,2);td=target[k].copy()
 # Unify levels in connected component of targeted parents sharing any edge.
 e2t=defaultdict(list)
 for fi in td:
  for e in pairs[fi]:e2t[tuple(e)].append(fi)
 seen=set()
 for fi in td:
  if fi in seen:continue
  stack=[fi];comp=[]
  while stack:
   i=stack.pop()
   if i in seen:continue
   seen.add(i);comp.append(i)
   for e in pairs[i]:stack.extend(e2t[tuple(e)])
  n=max(td[i]for i in comp)
  for i in comp:td[i]=n
 edgeN={}
 for i,n in td.items():
  for e in pairs[i]:edgeN[tuple(e)]=max(edgeN.get(tuple(e),1),n)
 coords=[v.copy()for v in X];sourceProv=[None]*len(X);edgeV={};interiorV={};child=[];parents=[];childBary=[];orientCount=0;boundaryCount=0;trans=0;exactCoordCount=0
 def get(fi,b,d):
  global_dummy=0
  nonzero=np.flatnonzero(b)
  if len(nonzero)==1:return int(F[fi,nonzero[0]])
  if len(nonzero)==2:
   i,j=map(int,nonzero);a,c=map(int,F[fi,[i,j]]);lo,hi=sorted((a,c));num=int(b[j]if c==hi else b[i]);fr=Fraction(num,d);key=(lo,hi,fr.numerator,fr.denominator)
   lookup=edgeV
  else:
   g=Fraction(int(b[0]),d);h=Fraction(int(b[1]),d);key=(fi,g,h);lookup=interiorV
  if key in lookup:return lookup[key]
  # dyadic barycentric arithmetic exactly in world F64; independent exact
  # Fraction equality against original Float32 source coordinates.
  p=(np.asarray(b,dtype=float)@X[F[fi]])/d
  for j in range(3):assert Fraction.from_float(float(p[j]))==sum(Fraction(int(b[i]),d)*Fraction.from_float(float(X[F[fi,i],j]))for i in range(3))
  idx=len(coords);coords.append(p);sourceProv.append((int(fi),[int(i)for i in b],int(d)));lookup[key]=idx;return idx
 for fi,f in enumerate(F):
  nes=[edgeN.get(tuple(e),1)for e in pairs[fi]];n=td.get(fi,1);d=max([n,*nes,4] if n==1 and max(nes)>1 else [n]);local=[];bary=[]
  def cv(b):
   b=tuple(b);bary.append(b);return get(fi,b,d)
  if n>1:
   assert n==d==max(nes) and all(q==n for q in nes),(k,fi,n,nes)
   ids={};bs={}
   for a in range(n+1):
    for b in range(n+1-a):
     t=(n-a-b,a,b);ids[(a,b)]=get(fi,t,d);bs[(a,b)]=t
   for a in range(n):
    for b in range(n-a):
     t=[(a,b),(a+1,b),(a,b+1)];local.append(([ids[v]for v in t],[bs[v]for v in t]))
     if a+b<n-1:
      t=[(a+1,b),(a+1,b+1),(a,b+1)];local.append(([ids[v]for v in t],[bs[v]for v in t]))
  elif max(nes)>1:
   trans+=1;bnd=[]
   for i in range(3):
    j=(i+1)%3;q=nes[i]
    for l in range(q):
     z=[0,0,0];z[i]=(q-l)*d//q;z[j]=l*d//q;bnd.append((get(fi,z,d),z))
   center=[d//2,d//4,d//4];c=get(fi,center,d)
   for i in range(len(bnd)):
    a,ba=bnd[i];b,bb=bnd[(i+1)%len(bnd)];local.append(([a,b,c],[ba,bb,center]))
  else:
   local=[(list(map(int,f)),[[1,0,0],[0,1,0],[0,0,1]])];d=1
  # Check exact positive barycentric oriented areas sum to the whole parent.
  sumdet=0;ec=Counter()
  for q,bs in local:
   a,b,c=[np.asarray(t,int)for t in bs];u=b-a;v=c-a;det=int(u[1]*v[2]-u[2]*v[1]);assert det>0,(k,fi,det);sumdet+=det;child.append(q);parents.append(fi);childBary.append([d,*map(int,bs[0]),*map(int,bs[1]),*map(int,bs[2])])
   for i,j in [(0,1),(1,2),(2,0)]:ec[tuple(sorted((q[i],q[j])))]+=1
  assert sumdet==d*d,(fi,sumdet,d*d);orientCount+=1
  assert set(ec.values())<= {1,2}
  expected=set()
  for i in range(3):
   j=(i+1)%3;nn=nes[i];vv=[]
   for l in range(nn+1):
    z=[0,0,0];z[i]=(nn-l)*d//nn;z[j]=l*d//nn;vv.append(get(fi,z,d))
   expected|={tuple(sorted((x,y)))for x,y in zip(vv,vv[1:])}
  assert {e for e,c in ec.items()if c==1}==expected,(k,fi)
  boundaryCount+=1
 X1=np.array(coords,dtype='<f8');F1=np.array(child,dtype='<u4');par=np.array(parents,dtype='<u4');bary=np.array(childBary,dtype='<u2');assert np.array_equal(X1[:len(X)],X)
 assert all(row is not None for row in sourceProv[len(X):])
 Y=cm.realmap(X1[len(X):])if len(X1)>len(X) else np.empty((0,3),'<f4');P1=np.concatenate([P,Y]).astype('<f4');assert np.array_equal(P1[:len(P)],P)
 # Exact original source endpoints remain; new vertex weights are NOT
 # promoted into original fixed owner metadata.
 E=np.unique(np.sort(F1[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);ar=lambda a:N(np.cross(a[F1[:,1]]-a[F1[:,0]],a[F1[:,2]]-a[F1[:,0]]));er=N(P1[E[:,1]].astype(float)-P1[E[:,0]].astype(float))/N(X1[E[:,1]]-X1[E[:,0]]);rr=ar(P1.astype(float))/ar(X1);assert np.isfinite(er).all()and np.isfinite(rr).all()
 eb=np.flatnonzero((er<.5)|(er>2));ab=np.flatnonzero((rr<.5)|(rr>2))
 # Quantify native map-to-chord residual for all specifically targeted children.
 sel=np.flatnonzero(np.isin(par,list(td)));p0=X1[F1[sel]].mean(1);ya=P1[F1[sel]].astype(float).mean(1);yt=cm.realmap(p0).astype(float);res=N(ya-yt)/.00555
 orig=np.array(sorted(td),int);q0=X[F[orig]].mean(1);qA=P[F[orig]].astype(float).mean(1);qT=cm.realmap(q0).astype(float);prev=N(qA-qT)/.00555
 Q=O/f'{k}-{tag}';X1.tofile(str(Q)+'-rest.f64');F1.tofile(str(Q)+'-faces.u32');P1.tofile(str(Q)+'-posed.f32');par.tofile(str(Q)+'-parents.u32');bary.tofile(str(Q)+'-bary.u16');np.savez_compressed(str(Q)+'-provenance.npz',newParent=np.array([q[0]for q in sourceProv[len(X):]],'<u4'),newBary=np.array([q[1]+[q[2]]for q in sourceProv[len(X):]],'<u2'))
 row={'muscle':k,'factor':factor,'sourceVertices':len(X),'sourceFaces':len(F),'newVertices':len(X1)-len(X),'newFaces':len(F1)-len(F),'targetParents':len(td),'transitionParents':trans,'parentAreaCoverageExact':orientCount,'parentBoundaryExact':boundaryCount,'sourceNewCoordinatesExact':len(X1)-len(X),'pinnedSourceExact':int(((w==0)|(w==1)).sum()),'allOriginalPositionBytesExact':True,'edgeBad':len(eb),'areaBad':len(ab),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(rr.min()),float(rr.max())],'badAreaChildIDs':ab.tolist(),'badAreaParentIDs':np.unique(par[ab]).tolist(),'badEdgeIDs':eb.tolist(),'oldParentChordResidualMaxMm':float(prev.max(initial=0)),'newTargetChordResidualMaxMm':float(res.max(initial=0)),'oldParentChordResidualP95Mm':float(np.quantile(prev,.95))if len(prev)else 0,'newTargetChordResidualP95Mm':float(np.quantile(res,.95))if len(res)else 0,'restSHA':H(X1.tobytes()),'facesSHA':H(F1.tobytes()),'posedSHA':H(P1.tobytes()),'parentsSHA':H(par.tobytes()),'barySHA':H(bary.tobytes()),'targetDivisions':td};rows.append(row);print({j:v for j,v in row.items()if j not in ('targetDivisions','badAreaChildIDs','badAreaParentIDs','badEdgeIDs')},flush=True)
 (O/f'{tag}-geometry0430.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
