"""Research-only conservative bidirectional triangle-surface distance
bound by actual target-surface witness + convex triangle containment.
Every source triangle is either bounded or recursively split; uncertain
or threshold-over samples remain failures. No clinical/release claim."""
from pathlib import Path
import numpy as np,json,sys,hashlib,importlib.util,time
G=Path('../grid0230');G0=Path('../grid1400/neighbor-raw1430');D=Path('../grid1400');tag=sys.argv[1];mode=sys.argv[2];tol=float(sys.argv[3]);cap=4000000;ts=time.time();H=lambda b:hashlib.sha256(b).hexdigest()
if mode=='neutral':
 z=np.load(G/(tag+'.npz'));R=np.fromfile(G0/'v59TrapMiddle-rawAtlas.bin','<f8').reshape(-1,3);RF=np.fromfile(G0/'v59TrapMiddle-faces.bin','<u4').reshape(-1,3);V=R[z['sourceVertexIds']];F=z['faces']
else:
 P=D/(tag+'-part');q=json.load(open(P/'receipt.json'));B=D/'middle-shoulder-gap-b0130-hybrid-part';r=json.load(open(B/'receipt.json'))
 def rd(p,meta,fn,typ,hs):
  b=(p/fn).read_bytes();assert H(b)==meta[hs];return np.frombuffer(b,typ).reshape(-1,3)
 R=rd(B,r,'middle-decoded.bin','<f8','decodedSHA')/.00555;RF=rd(B,r,'middle-faces.bin','<u4','facesSHA');V=rd(P,q,'middle-decoded.bin','<f8','decodedSHA')/.00555;F=rd(P,q,'middle-faces.bin','<u4','facesSHA')
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
rows=[]
for label,A,AF,B,BF in [('raw-to-lod',R,RF,V,F),('lod-to-raw',V,F,R,RF)]:
 # For each triangle center, the native barycentric witness corresponds
 # to an actual point of one target triangle. For all source triangle
 # vertices, distance to that *same point* bounds distance to surface.
 # Triangle convexity gives the same bound throughout without assuming
 # closest point or sign stability. Conservative floating slack1e-7mm.
 T=A[AF];parents=np.arange(len(T),dtype='<u4');hist=[];bad=[];resolvedParents=np.zeros(len(T),bool);certTriangles=0;maxCert=0.;maxSample=0.;total=0
 with nd.Mesh(B,BF)as M:
  for lv in range(7):
   if len(T)==0:break
   if total+len(T)>cap:break
   query=T.mean(1);d,f,b,flag,_=M.query(query,threads=4);target=B[BF[f]];w=np.einsum('ij,ijk->ik',b,target);error=np.abs(np.linalg.norm(query-w,axis=1)-np.abs(d));assert error.max(initial=0)<1e-7
   # Ensure witness itself lies on target triangle (tolerance then
   # recompute using clamped barycentric weights, never extrapolate).
   b0=np.maximum(b,0);b0/=b0.sum(1)[:,None];w=np.einsum('ij,ijk->ik',b0,target)
   ub=np.linalg.norm(T-w[:,None,:],axis=2).max(1)+1e-7
   dist=np.abs(d);maxSample=max(maxSample,float(dist.max(initial=0)));adverse=dist>tol;certain=ub<=tol;certain&=~adverse
   total+=len(T);certTriangles+=int(certain.sum());maxCert=max(maxCert,float(ub[certain].max(initial=0)))
   for i in np.flatnonzero(adverse)[:100-len(bad)]:bad.append(dict(parent=int(parents[i]),center=query[i].tolist(),distanceMm=float(dist[i]),witnessUpperMm=float(ub[i])))
   keep=~certain&~adverse;hist.append(dict(level=lv,triangles=len(T),bounded=int(certain.sum()),adverse=int(adverse.sum()),remaining=int(keep.sum()),nonzeroFlag=int(((flag!=0)&(dist>1e-6)).sum()),maxBoundCertified=float(ub[certain].max(initial=0)),maxSample=float(dist.max(initial=0))));print(label,hist[-1],flush=True)
   T=T[keep];parents=parents[keep]
   if not len(T) or adverse.any():break
   if lv==6:break
   a,c,e=T[:,0],T[:,1],T[:,2];ab=(a+c)/2;bc=(c+e)/2;ca=(e+a)/2;T=np.concatenate([np.stack([a,ab,ca],1),np.stack([ab,c,bc],1),np.stack([ca,bc,e],1),np.stack([ab,bc,ca],1)]);parents=np.tile(parents,4)
 row=dict(direction=label,thresholdMm=tol,allTrianglesBounded=not len(T)and not bad,remainingTriangles=len(T),maxCertifiedBoundMm=maxCert,maxSampleDistanceMm=maxSample,totalQueries=total,certifiedSubtriangles=certTriangles,history=hist,adverseWitnesses=bad,releaseReady=False);rows.append(row)
q=dict(scope=__doc__,candidate=tag,mode=mode,thresholdMm=tol,rows=rows,allBounded=all(x['allTrianglesBounded'] for x in rows),seconds=time.time()-ts,releaseReady=False);(G/(tag+'-'+mode+'-distance-bound0230.json')).write_text(json.dumps(q,indent=2));print(q['allBounded'],q['seconds'])
