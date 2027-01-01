"""Map native upper-only new/lost-border pixels into already exact H24/H6
source partition. All target clavicle-lip vertices are outside prior H3
patch. Compare source and actual child normals, identify artificial local
creases and existing anatomical source curvature separately."""
from pathlib import Path
import numpy as np,json,hashlib
C=Path('../grid0930');D=Path('research/20270101-0930');P=C/'d3';b=json.load(open(P/'manifest.json'));r=next(x for x in b['rows']if x['kind']=='v59TrapUpper');H=lambda a:hashlib.sha256(a.tobytes()).hexdigest()
V=np.fromfile(P/r['hi'],'<f4').reshape(-1,3).astype(float)+np.fromfile(P/r['lo'],'<f4').reshape(-1,3);assert H(V)==r['decodedSHA'];V/=.00555
F=np.fromfile(P/r['f'],'<u4').reshape(-1,3);assert H(F)==r['facesSHA']
a=np.load('../grid1800/upper132-local-h6-1800-source1800/source.npz');q=json.load(open('../grid1800/upper132-local-h6-1800-source1800/receipt.json'));X=a['sourceMm'];assert H(X)==q['sourceMmSHA'];N=len(X)
lo=np.array([72.,312.,12.]);hi=np.array([120.,336.,60.]);ok=(F<N).all(1);Fsafe=F[ok];ix=np.flatnonzero(ok);inside=((X>=lo-1e-8)&(X<=hi+1e-8)).all(1)
patchFaces=ix[inside[Fsafe].all(1)];mask=np.zeros(len(F),bool);mask[patchFaces]=True
A=X[F[patchFaces]];B=V[F[patchFaces]]
def norm(t):
 n=np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]);return n/np.linalg.norm(n,axis=1)[:,None]
ns=norm(A);np0=norm(B)
E=np.sort(F[patchFaces][:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1);ef=np.repeat(np.arange(len(patchFaces)),3);order=np.lexsort((E[:,1],E[:,0]));E=E[order];ef=ef[order];con=np.flatnonzero(np.all(E[1:]==E[:-1],axis=1));edges=E[con];adj=np.c_[ef[con],ef[con+1]];assert np.all(adj[:,0]!=adj[:,1])
def ang(n):return np.rad2deg(np.arccos(np.clip(np.einsum('ij,ij->i',n[adj[:,0]],n[adj[:,1]]),-1,1)))
src=ang(ns);pose=ang(np0);Z=np.load(C/'upper-new-visible0930.npz');samples=np.concatenate([Z['rows'],Z['lostBoundary']]);visFaces=samples[:,4].astype(int);vflag=np.isin(patchFaces,visFaces);v= vflag[adj].any(1)
# Candidate new clavicle region only: yaws 0/315 and known source patch.
region=samples[np.isin(samples[:,0],[0,315]) & np.isin(samples[:,4].astype(int),patchFaces)];fore=np.isin(patchFaces,region[:,4].astype(int));vr=fore[adj].any(1)
stat={}
for k,m in [('allPatch',np.ones(len(adj),bool)),('actualVisibleChange',v),('clavicleNewOrLostBoundary',vr)]:
 for l,sm in [('allSource',np.ones(len(adj),bool)),('sourcePlanar',src<1e-5),('sourceSmoothLt5',src<5)]:
  u=m&sm;d=pose[u]-src[u];stat[k+'/'+l]={'edges':int(u.sum()),'sourceMaxDeg':float(src[u].max(initial=0)),'poseMaxDeg':float(pose[u].max(initial=0)),'increaseGT10':int((d>10).sum()),'increaseGT20':int((d>20).sum()),'posedGT20':int((pose[u]>20).sum()),'posedGT30':int((pose[u]>30).sum()),'posedGT45':int((pose[u]>45).sum())}
select=vr&(src<5)&(pose-src>10);cand=[]
for i in np.flatnonzero(select):
 e=edges[i];f=patchFaces[adj[i]];mid=X[e].mean(0)
 cand.append({'edge':e.tolist(),'adjacentFaces':f.tolist(),'sourceMidMm':mid.tolist(),'posedMidMm':V[e].mean(0).tolist(),'sourceDihedralDeg':float(src[i]),'posedDihedralDeg':float(pose[i]),'increaseDeg':float(pose[i]-src[i]),'sourceLengthMm':float(np.linalg.norm(X[e[0]]-X[e[1]]))})
cand.sort(key=lambda x:-x['increaseDeg'])
q={'scope':__doc__,'sourcePatchLo':lo.tolist(),'sourcePatchHi':hi.tolist(),'candidateDecodedSHA':r['decodedSHA'],'patchFaces':len(patchFaces),'nativeChangedPixelsMappedToPatch':int(np.isin(visFaces,patchFaces).sum()),'clavicleRegionPixelsMappedToPatch':len(region),'stats':stat,'witnesses':cand,'releaseReady':False}
(D/'upper-lip-diagnosis0930.json').write_text(json.dumps(q,indent=2));print('patch',len(patchFaces),'target',len(region),stat['clavicleNewOrLostBoundary/sourcePlanar'],stat['clavicleNewOrLostBoundary/sourceSmoothLt5'],'witness',len(cand));print(cand[:3])
