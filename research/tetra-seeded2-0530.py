"""Constrained tetrahedralization and local-volume diagnostic on exact closed research meshes.
Only the major connected source component is considered if minor components exist.
No clinical or release qualification; harmonic extension is a mathematical diagnostic."""
from pathlib import Path
import json,hashlib,base64,gzip,zipfile,io,subprocess,time
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.sparse.linalg import spsolve
R=Path('research');OUT=Path('test-results/v077-tetra-seeded2-0530');OUT.mkdir(parents=True,exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
def pack(name):
 m=json.loads((R/f'v077-20261229-0500-{name}-manifest.json').read_text());chunks=[]
 for x in m['parts']:
  b=(R/x['name']).read_bytes();assert len(b)==x['bytes']and H(b)==x['sha256'];chunks.append(b)
 b=b''.join(chunks);assert len(b)==m['bytes']and H(b)==m['sha256'];return b,m
topo,tm=pack('topology');lift,lm=pack('lift')
Z=zipfile.ZipFile(io.BytesIO(topo));poses=json.loads(gzip.decompress(lift))['rows']
def q(v):
 return [float(x)for x in np.quantile(v,[0,.01,.05,.5,.95,.99,1])]if len(v)else []
def weighted_quant(values,weight,qs=(0,.01,.05,.5,.95,.99,1)):
 i=np.argsort(values);x=values[i];w=weight[i];c=np.cumsum(w)/w.sum()
 return [float(x[np.minimum(len(x)-1,np.searchsorted(c,t,side='left'))]) for t in qs]
def volume(V,F):
 P=V-V.mean(0);return float(np.einsum('ij,ij->i',P[F[:,0]],np.cross(P[F[:,1]],P[F[:,2]])).sum()/6)
def vertices_components(V,F):
 E=np.sort(F[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);S=coo_matrix((np.ones(len(E)),(E[:,0],E[:,1])),shape=(len(V),len(V))).tocsr();n,L=connected_components(S,directed=False)
 assert (L[F]==L[F[:,0],None]).all()
 sz=np.bincount(L);k=int(np.argmax(sz));idx=np.flatnonzero(L==k);vm=np.full(len(V),-1,int);vm[idx]=np.arange(len(idx));G=vm[F[L[F[:,0]]==k]]
 return idx,G,n,sorted(sz.tolist(),reverse=True)
def write_poly(path,V,F):
 with path.open('w')as f:
  f.write(f'{len(V)} 3 0 0\n')
  for j,v in enumerate(V,1):f.write(f'{j} {v[0]:.17g} {v[1]:.17g} {v[2]:.17g}\n')
  f.write(f'{len(F)} 0\n')
  for t in F+1:f.write(f'1 0\n3 {t[0]} {t[1]} {t[2]}\n')
  f.write('0\n0\n')
def read_table(p,cols):
 rows=[]
 for l in p.read_text().splitlines():
  a=l.split('#')[0].split()
  if a:rows.append(a)
 n=int(rows[0][0]);assert len(rows)==n+1
 vals=np.array([[float(v)for v in a[:cols]]for a in rows[1:]],float)
 return vals
def det(V,T):
 E=np.stack([V[T[:,i]]-V[T[:,0]]for i in [1,2,3]],axis=2);return np.linalg.det(E),E
def check_mesh(V,F,tetdir,stem,seeds):
 poly=tetdir/f'{stem}.poly';write_poly(poly,np.vstack([V,seeds]),F);start=time.time()
 try:
  run=subprocess.run(['tetgen','-pYQ',poly.name],cwd=tetdir,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=110)
  log=run.stdout
 except subprocess.TimeoutExpired as e:
  return {'success':False,'reason':'tetgen timeout','seconds':time.time()-start},None
 (tetdir/f'{stem}-tetgen.log').write_text(log)
 if run.returncode or not (tetdir/f'{stem}.1.node').is_file():
  return {'success':False,'reason':'tetgen did not produce a conforming mesh','code':run.returncode,'tail':log[-4000:],'seconds':time.time()-start},None
 nd=read_table(tetdir/f'{stem}.1.node',4);el=read_table(tetdir/f'{stem}.1.ele',5);W=nd[:,1:];ids=nd[:,0].astype(int);idx={int(x):i for i,x in enumerate(ids)};T=np.array([[idx[int(v)]for v in row[1:]]for row in el],int)
 distances,src2tet=cKDTree(W).query(V);maxerr=float(distances.max());bijective=len(np.unique(src2tet))==len(V)
 faces=np.sort(T[:,[[1,2,3],[0,2,3],[0,1,3],[0,1,2]]].reshape(-1,3),axis=1);U,C=np.unique(faces,axis=0,return_counts=True);boundary=U[C==1];expected=np.sort(src2tet[F],axis=1);key=lambda a:a[np.lexsort(a.T[::-1])]
 exact_boundary=boundary.shape==expected.shape and np.array_equal(key(boundary),key(expected))
 de,E=det(W,T);absvol=abs(de)/6;sv=volume(V,F);ratio=float(absvol.sum()/abs(sv));cond=np.linalg.cond(E)
 seedErr,seedIdx=cKDTree(W).query(seeds);seedPreserved=bool(len(np.unique(seedIdx))==len(seeds) and seedErr.max()<=1e-7 and not np.intersect1d(seedIdx,src2tet).size)
 valid=seedPreserved and bijective and maxerr<=1e-7 and exact_boundary and C.max()<=2 and (absvol>1e-12).all() and abs(ratio-1)<1e-6
 result={'success':bool(valid),'returnCode':run.returncode,'seedCount':len(seeds),'seedPreserved':seedPreserved,'seedMaxErrorMm':float(seedErr.max()),'tetNodes':len(W),'tetCount':len(T),'interiorNodes':int(len(W)-len(src2tet)),'boundaryFaces':len(boundary),'expectedFaces':len(F),'boundaryExact':bool(exact_boundary),'sourcePointBijection':bool(bijective),'maxBoundaryMappingMm':maxerr,'tetVolumeMm3':float(absvol.sum()),'surfaceSignedVolumeMm3':sv,'volumeRatio':ratio,'tetVolumeQuantileMm3':q(absvol),'elementConditionQuantile':q(cond),'conditionAbove1e4':int((cond>1e4).sum()),'seconds':time.time()-start}
 if not valid:return result,None
 return result,(W,T,src2tet,de,E,absvol)
def harmonic(data,P,F):
 W,T,I,de,E,absvol=data
 inv=np.linalg.inv(E);B=np.concatenate([-inv.sum(1)[:,None,:],inv],axis=1);K0=absvol[:,None,None]*np.einsum('nik,njk->nij',B,B)
 rr=np.broadcast_to(T[:,:,None],K0.shape).ravel();cc=np.broadcast_to(T[:,None,:],K0.shape).ravel();K=coo_matrix((K0.ravel(),(rr,cc)),shape=(len(W),len(W))).tocsr()
 X=W.copy();X[I]=P;interior=np.setdiff1d(np.arange(len(W)),I)
 if len(interior):X[interior]=spsolve(K[interior][:,interior].tocsc(),-K[interior][:,I]@P)
 assert np.isfinite(X).all() and np.array_equal(X[I],P)
 de2,_=det(X,T);ratio=de2/de;sv=volume(P,F);tet_sum=float((de2*np.sign(de)/6).sum())
 residual=float(abs((K@X)[interior]).max())if len(interior)else 0.
 # Volume ratio is calculated for all cells, including inverted ones.
 return {'exactBoundary':True,'harmonicResidual':residual,'poseSignedSurfaceVolumeMm3':sv,'poseOrientedTetVolumeMm3':tet_sum,'relativeVolumeClosureError':abs(tet_sum-sv)/max(abs(sv),1e-20),'elementVolumeRatioQuantile':q(ratio),'materialRestVolumeWeightedRatioQuantile':weighted_quant(ratio,absvol),'nonpositiveElements':int((ratio<=0).sum()),'nonpositiveRestVolumeFraction':float(absvol[ratio<=0].sum()/absvol.sum()),'bandOutElements':int(((ratio<.5)|(ratio>2)).sum()),'bandOutRestVolumeFraction':float(absvol[(ratio<.5)|(ratio>2)].sum()/absvol.sum()),'mappedTotalRatio':tet_sum/absvol.sum(),'localMaterialPass':False,'warning':'Harmonic mathematical interior completion, not verified tissue or a continuum proof.'}

import trimesh
results=[]
for id in ['v60DeltPost','v60PecAbd']:
 b=Z.read(id+'-link.npz');entry=next(x for x in tm['npz']if x['name']==id+'-link.npz');assert H(b)==entry['sha256'];p=np.load(io.BytesIO(b));V=p['positionsMm'];F=p['faces'].astype(int);idx,G,n,sizes=vertices_components(V,F);V0=V[idx];td=OUT/id;td.mkdir(exist_ok=True)
 row={'id':id,'sourceVertices':len(V),'sourceFaces':len(F),'majorVertices':len(idx),'majorFaces':len(G),'components':n,'componentSizes':sizes,'variants':[]}
 if id=='v60DeltPost':
  poly=td/'diagnose.poly';write_poly(poly,V0,G)
  for flag in ['-dV','-pYV']:
   try:
    run=subprocess.run(['stdbuf','-oL','-eL','tetgen',flag,poly.name],cwd=td,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=90)
    log=run.stdout;code=run.returncode
   except subprocess.TimeoutExpired as e:log=str(e);code=-999
   (td/f'diagnose-{flag[1:]}.log').write_text(log)
   lines=log.splitlines();row['variants'].append({'flag':flag,'code':code,'interestingLines':[x for x in lines if any(s in x.lower()for s in ['intersect','facet','segment','error','warning','degener','duplicate','tetrahedron'])][-50:],'tail':log[-3000:]})
 else:
  mesh=trimesh.Trimesh(vertices=V0,faces=G,process=False);assert mesh.is_watertight and mesh.is_winding_consistent
  for spacing in [3.,2.]:
   try:
    lo=V0.min(0);hi=V0.max(0);axes=[np.arange(lo[i]+spacing*.5,hi[i],spacing)for i in range(3)];grid=np.stack(np.meshgrid(*axes,indexing='ij'),axis=-1).reshape(-1,3)
    print('grid',spacing,len(grid),flush=True);inside=np.concatenate([mesh.contains(grid[k:k+96])for k in range(0,len(grid),96)]);pts=grid[inside];print('inside',spacing,len(pts),flush=True)
    di=np.concatenate([trimesh.proximity.closest_point(mesh,pts[k:k+96])[1]for k in range(0,len(pts),96)]);seeds=pts[di>=.35*spacing];assert len(seeds)>0;print('seeds',spacing,len(seeds),flush=True)
    v={'spacingMm':spacing,'gridPoints':len(grid),'insideBeforeMargin':len(pts),'interiorSeeds':len(seeds),'minSourceSurfaceDistanceMm':float(di[di>=.35*spacing].min()),'variants':[]}
    info,data=check_mesh(V0,G,td,f'grid{int(spacing)}',seeds);v['tetrahedralization']=info
    if data is not None:
     W,T,I,de,E,absvol=data
     for po in poses:
      if po['id']!=id:continue
      raw=base64.b64decode(po['positionsB64']);f=base64.b64decode(po['facesB64']);assert H(raw)==po['positionsSha'] and H(f)==po['facesSha'];assert np.array_equal(np.frombuffer(f,'<u4').reshape(-1,3),F)
      Q=np.frombuffer(raw,'<f4').reshape(-1,3).astype(float)/.00555
      rr=harmonic(data,Q[idx],G);rr.update(elev=po['elev'],poseSha=po['positionsSha']);v['variants'].append(rr)
     np.savez_compressed(td/f'grid{int(spacing)}-diagnostic-tets.npz',nodesMm=W,elements=T,sourceBoundaryIndices=idx,tetBoundaryIndices=I,restSignedDet=de,restVolume=absvol)
    row['variants'].append(v);print('seed variant finished',spacing,json.dumps(v),flush=True);(OUT/'receipt-partial.json').write_text(json.dumps({'rows':results+[row],'complete':False},indent=2))
   except Exception as e:row['variants'].append({'spacingMm':spacing,'error':repr(e)})
 results.append(row);print(json.dumps(row,ensure_ascii=False),flush=True);(OUT/'receipt.json').write_text(json.dumps({'scope':'Seeded interior mathematical diagnostic; exact boundary and two independent seed resolutions; posterior source PLC failure diagnosis only. No clinical or release qualification.','rows':results,'complete':len(results)==2,'releaseReady':False},indent=2))
