"""Re-triangulate only failing transition parent polygons without moving
any source OR posed coordinate, using an exact boundary-constrained
dynamic program over existing dyadic source boundary points. Choose only
source-nondegenerate triangles with unchanged 0.5–2 edge/area bounds."""
from pathlib import Path
import numpy as np,json,hashlib,sys
from collections import Counter,defaultdict
from functools import lru_cache
D=Path('work0500/results');src=sys.argv[1];dst=src+'ear';H=lambda b:hashlib.sha256(b).hexdigest();N=lambda z:np.linalg.norm(z,axis=-1);r=json.load(open(D/f'{src}-geometry0500.json'));rows=[]
for m in r['rows']:
 k=m['muscle'];P=D/f'{k}-{src}';Q=D/f'{k}-{dst}';X=np.fromfile(str(P)+'-rest.f64','<f8').reshape(-1,3);Y=np.fromfile(str(P)+'-posed.f32','<f4').reshape(-1,3);F=np.fromfile(str(P)+'-faces.u32','<u4').reshape(-1,3);par=np.fromfile(str(P)+'-parents.u32','<u4');bary=np.fromfile(str(P)+'-bary.u16','<u2').reshape(-1,10);fix={i for i in m['badAreaParentIDs']if int((par==i).sum())>1 and str(i)not in m['targetDivisions']};newF=[];pp=[];bb=[];history=[];seen=set()
 for i in range(len(F)):
  p=int(par[i])
  if p not in fix:newF.append(F[i]);pp.append(p);bb.append(bary[i]);continue
  if p in seen:continue
  seen.add(p);ids=np.flatnonzero(par==p);d=int(bary[ids[0],0]);assert (bary[ids,0]==d).all();B={int(v):tuple(map(int,b))for fi in ids for v,b in zip(F[fi],bary[fi,1:].reshape(3,3))}
  # all boundary points in parent-oriented order, no repeated corners
  loop=[]
  for a in range(3):
   b=(a+1)%3;c=(a+2)%3;q=[v for v,z in B.items()if z[c]==0 and z[a]>0];q.sort(key=lambda v:B[v][b]);loop.extend(q)
  assert len(loop)==len(set(loop))and len(loop)>=3
  def tri(a,b,c):
   v=[loop[a],loop[b],loop[c]];u=np.array(B[v[1]])-B[v[0]];z=np.array(B[v[2]])-B[v[0]];det=int(u[1]*z[2]-u[2]*z[1])
   if det<=0:return None
   T=X[v];U=Y[v].astype(float);e=N(U-U[[1,2,0]])/N(T-T[[1,2,0]]);ar=N(np.cross(U[1]-U[0],U[2]-U[0]))/N(np.cross(T[1]-T[0],T[2]-T[0]));bad=int(((e<.5)|(e>2)).sum())+int(ar<.5 or ar>2);# use smallest normalized edge/area margin as tie-break
   margin=min(float(e.min()-.5),float(2-e.max()),float(ar-.5),float(2-ar));quality=min(margin,1.)
   return v,det,bad,quality
  @lru_cache(None)
  def solve(a,c):
   if c-a<2:return (0,1.,[])
   best=None
   for b in range(a+1,c):
    q=tri(a,b,c)
    if q is None:continue
    l=solve(a,b);r=solve(b,c)
    if l is None or r is None:continue
    z=(q[2]+l[0]+r[0],min(q[3],l[1],r[1]),l[2]+r[2]+[q])
    if best is None or (z[0],-z[1])<(best[0],-best[1]):best=z
   return best
  res=solve(0,len(loop)-1);assert res is not None
  history.append({'parent':p,'boundaryVertices':len(loop),'chosenShapeViolations':res[0],'margin':res[1],'oldChildren':len(ids),'newChildren':len(res[2])});print(k,history[-1],flush=True)
  assert sum(q[1]for q in res[2])==d*d
  ec=Counter()
  for q in res[2]:
   f=q[0];newF.append(f);pp.append(p);bb.append([d,*B[f[0]],*B[f[1]],*B[f[2]]])
   for a,b in [(0,1),(1,2),(2,0)]:ec[tuple(sorted((f[a],f[b])))]+=1
  assert {e for e,c in ec.items()if c==1}=={tuple(sorted((loop[i],loop[(i+1)%len(loop)])))for i in range(len(loop))}
 assert seen==fix
 G=np.array(newF,'<u4');P1=np.array(pp,'<u4');B1=np.array(bb,'<u2');E=np.unique(np.sort(G[:,[0,1,1,2,2,0]].reshape(-1,2),axis=1),axis=0);ar=lambda z:N(np.cross(z[G[:,1]]-z[G[:,0]],z[G[:,2]]-z[G[:,0]]));rr=N(Y[E[:,1]].astype(float)-Y[E[:,0]].astype(float))/N(X[E[:,1]]-X[E[:,0]]);aa=ar(Y.astype(float))/ar(X);bad=np.flatnonzero((aa<.5)|(aa>2));eb=np.flatnonzero((rr<.5)|(rr>2));G.tofile(str(Q)+'-faces.u32');P1.tofile(str(Q)+'-parents.u32');B1.tofile(str(Q)+'-bary.u16');X.tofile(str(Q)+'-rest.f64');Y.tofile(str(Q)+'-posed.f32')
 row={**m,'tag':dst,'retriangulatedParents':history,'newFaces':len(G)-m['sourceFaces'],'edgeBad':len(eb),'areaBad':len(bad),'edgeRange':[float(rr.min()),float(rr.max())],'areaRange':[float(aa.min()),float(aa.max())],'badAreaParentIDs':np.unique(P1[bad]).tolist(),'badAreaChildIDs':bad.tolist(),'badEdgeIDs':eb.tolist(),'facesSHA':H(G.tobytes()),'parentsSHA':H(P1.tobytes()),'barySHA':H(B1.tobytes())}
 rows.append(row);print(k,'final',len(eb),len(bad),flush=True)
(D/f'{dst}-geometry0500.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2))
