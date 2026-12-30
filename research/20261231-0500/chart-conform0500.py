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
D=Path('work0500');O=D/'results';R=Path('/tmp/stock-trap-high0330/reference');factor=int(sys.argv[1]);tag=f'chartref{factor}';assert factor in (1,2)
sp=importlib.util.spec_from_file_location('common',Path('work0500/chart-map0500.py'));cm=importlib.util.module_from_spec(sp);sp.loader.exec_module(cm);H=lambda b:hashlib.sha256(b).hexdigest();N=lambda v:np.linalg.norm(v,axis=-1)
mr=json.load(open(O/'chart-multirefine0500.json'));target=defaultdict(dict)
for r in mr['rows']:
 for i,n in r['targetDivisions'].items():
  if int(n)<=8:target[r['muscle']][int(i)]=int(n)*factor
rows=[]
for k in cm.keys:
 X=np.fromfile(R/f'{k}-rest.bin','<f4').reshape(-1,3).astype(float);F=np.fromfile(R/f'{k}-faces.bin','<u4').reshape(-1,3);w=np.fromfile(R/f'{k}-weights.bin','<f4');Ps={a:np.fromfile(O/f'{k}-chartbest-{a}.f32','<f4').reshape(-1,3)for a in cm.angles};P=Ps[135];assert len(X)==len(P)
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
 coords=[v.copy()for v in X];sourceProv=[None]*len(X);edgeV={};interiorV={};child=[];parents=[];childBary=[];orientCount=0;boundaryCount=0;trans=0;transitionIDs=[];exactCoordCount=0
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
   trans+=1;transitionIDs.append(fi);bnd=[]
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
 # Same source topology and exact original owner bytes for every pose.
 YS={a:np.concatenate([Ps[a],cm.mapworld(X1[len(X):],a)]).astype('<f4')for a in cm.angles}
 assert all(np.array_equal(YS[a][:len(X)],Ps[a])for a in cm.angles)
 # Optimize every transition parent with one triangulation for ALL four poses.
 from functools import lru_cache
 outF=[];outP=[];outB=[];seen=set();fix=set(transitionIDs);rep=[]
 for i in range(len(F1)):
  pp=int(par[i])
  if pp not in fix:outF.append(F1[i]);outP.append(pp);outB.append(bary[i]);continue
  if pp in seen:continue
  seen.add(pp);ix=np.flatnonzero(par==pp);d=int(bary[ix[0],0]);B={int(v):tuple(map(int,q)) for j in ix for v,q in zip(F1[j],bary[j,1:].reshape(3,3))};loop=[]
  for a in range(3):
   b=(a+1)%3;c=(a+2)%3;z=[v for v,q in B.items()if q[c]==0 and q[a]>0];z.sort(key=lambda v:B[v][b]);loop.extend(z)
  assert len(loop)==len(set(loop))
  def tri(i,j,k0):
   v=[loop[i],loop[j],loop[k0]];x,y,z=[np.array(B[t])for t in v];u=y-x;w=z-x;det=int(u[1]*w[2]-u[2]*w[1])
   if det<=0:return None
   T=X1[v];le=N(T-T[[1,2,0]]);ar=N(np.cross(T[1]-T[0],T[2]-T[0]));bad=0;margin=1.
   for angle,Y in YS.items():
    U=Y[v].astype(float);er=N(U-U[[1,2,0]])/le;rr=N(np.cross(U[1]-U[0],U[2]-U[0]))/ar;bad+=int(((er<.5)|(er>2)).sum())+int(rr<.5 or rr>2);margin=min(margin,float(er.min()-.5),float(2-er.max()),float(rr-.5),float(2-rr))
   return v,det,bad,margin
  @lru_cache(None)
  def solve(i,k0):
   if k0-i<2:return 0,1.,[]
   best=None
   for j in range(i+1,k0):
    t=tri(i,j,k0)
    if t is None:continue
    l=solve(i,j);r=solve(j,k0)
    if l is None or r is None:continue
    z=(t[2]+l[0]+r[0],min(t[3],l[1],r[1]),l[2]+r[2]+[t])
    if best is None or (z[0],-z[1])<(best[0],-best[1]):best=z
   return best
  sol=solve(0,len(loop)-1);assert sol is not None and sum(t[1]for t in sol[2])==d*d
  ec=Counter()
  for t in sol[2]:
   v=t[0];outF.append(v);outP.append(pp);outB.append([d,*B[v[0]],*B[v[1]],*B[v[2]]])
   for a,b in [(0,1),(1,2),(2,0)]:ec[tuple(sorted((v[a],v[b])))]+=1
  assert {e for e,n in ec.items()if n==1}=={tuple(sorted((loop[i],loop[(i+1)%len(loop)])))for i in range(len(loop))}
  rep.append({'parent':pp,'boundaryVertices':len(loop),'chosenShapeViolationsAllAngles':sol[0],'oldChildren':len(ix),'newChildren':len(sol[2])})
 F1=np.array(outF,'<u4');par=np.array(outP,'<u4');bary=np.array(outB,'<u2')
 E=np.unique(np.sort(F1[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);ar=lambda a:N(np.cross(a[F1[:,1]]-a[F1[:,0]],a[F1[:,2]]-a[F1[:,0]]));summary=[]
 for a,Y in YS.items():
  er=N(Y[E[:,1]].astype(float)-Y[E[:,0]].astype(float))/N(X1[E[:,1]]-X1[E[:,0]]);rr=ar(Y.astype(float))/ar(X1)
  eb=np.flatnonzero((er<.5)|(er>2));ab=np.flatnonzero((rr<.5)|(rr>2));row={'angle':a,'edgeBad':len(eb),'areaBad':len(ab),'edgeRange':[float(er.min()),float(er.max())],'areaRange':[float(rr.min()),float(rr.max())],'badAreaParentIDs':np.unique(par[ab]).tolist(),'badAreaChildIDs':ab.tolist(),'badEdgeIDs':eb.tolist(),'posedSHA':H(Y.tobytes())};summary.append(row);Y.tofile(O/f'{k}-{tag}-{a}.f32')
 Q=O/f'{k}-{tag}';X1.tofile(str(Q)+'-rest.f64');F1.tofile(str(Q)+'-faces.u32');par.tofile(str(Q)+'-parents.u32');bary.tofile(str(Q)+'-bary.u16');np.savez_compressed(str(Q)+'-provenance.npz',newParent=np.array([q[0]for q in sourceProv[len(X):]],'<u4'),newBary=np.array([q[1]+[q[2]]for q in sourceProv[len(X):]],'<u2'))
 row={'muscle':k,'factor':factor,'sourceVertices':len(X),'sourceFaces':len(F),'newVertices':len(X1)-len(X),'newFaces':len(F1)-len(F),'targetParents':len(td),'transitionParents':trans,'parentAreaCoverageExact':orientCount,'parentBoundaryExact':boundaryCount,'sourceNewCoordinatesExact':len(X1)-len(X),'pinnedSourceExact':int(((w==0)|(w==1)).sum()),'allOriginalPositionBytesExact':True,'restSHA':H(X1.tobytes()),'facesSHA':H(F1.tobytes()),'parentsSHA':H(par.tobytes()),'barySHA':H(bary.tobytes()),'targetDivisions':td,'transitionRepair':rep,'poseResults':summary};rows.append(row);print(k,row['newVertices'],row['newFaces'],[(z['angle'],z['edgeBad'],z['areaBad'])for z in summary],flush=True)
 (O/f'{tag}-geometry0500.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'allAnglesSharedTopology':True,'releaseReady':False},indent=2))
