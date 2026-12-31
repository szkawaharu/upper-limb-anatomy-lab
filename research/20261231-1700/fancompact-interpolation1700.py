"""Shade-normal proxy at each removed centroid. Compare original smooth
normal to barycentric interpolation of retained original normals vs
recomputed compact normals at exact same source point. This does not
substitute rendered image or physical device tests."""
from pathlib import Path
import numpy as np,json,hashlib,time
D=Path('../grid1400');G=Path('../grid1700');H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time()
A=D/'middle-last-local-h2-1600-combined-adaptive1630-part';B=D/'middle-adaptive-fancompact-1700-part';r=json.load(open(A/'receipt.json'));q=json.load(open(B/'receipt.json'));z=np.load(G/'fan-remap1700.npz');keep=z['keptOriginalVertexIds'];removed=z['removedCenters']
def rd(P,file,t,sha):
 b=(P/file).read_bytes();assert H(b)==sha;return np.frombuffer(b,t).reshape(-1,3)
def norms(V,F):
 F=F.astype(int);a,b,c=V[F[:,0]],V[F[:,1]],V[F[:,2]];n=np.cross(b-a,c-a);x=np.zeros((len(V),3));np.add.at(x,F.ravel(),np.repeat(n,3,axis=0));l=np.linalg.norm(x,axis=1);assert np.all(l>0);return (x/l[:,None]).astype('<f4')
X=rd(A,'middle-source-mm.bin','<f8',r['sourceMmSHA']);Y=rd(B,'middle-source-mm.bin','<f8',q['sourceMmSHA']);V=rd(A,'middle-decoded.bin','<f8',r['decodedSHA']);W=rd(B,'middle-decoded.bin','<f8',q['decodedSHA']);F=rd(A,'middle-faces.bin','<u4',r['facesSHA']);Gf=rd(B,'middle-faces.bin','<u4',q['facesSHA']);assert np.array_equal(X[keep],Y) and np.array_equal(V[keep],W)
pa=np.fromfile(A/'middle-parents.bin','<u4');pb=np.fromfile(B/'middle-parents.bin','<u4');assert H(pa.tobytes())==r['parentSHA']and H(pb.tobytes())==q['parentSHA']
orig=norms(V,F).astype(float);pres=orig[keep];fresh=norms(W,Gf).astype(float);owner=np.full(len(X),2**32-1,'<u4');np.minimum.at(owner,F.ravel(),np.repeat(pa,3));ids=owner[removed];idx=np.argsort(pb,kind='stable');counts=np.bincount(pb,minlength=max(pb)+1);bound=np.r_[0,np.cumsum(counts)];d1=[];d2=[];errs=[];skips=[]
def angle(a,b):return np.degrees(np.arccos(np.clip(np.dot(a,b)/(np.linalg.norm(a)*np.linalg.norm(b)),-1,1)))
for i,p in zip(removed,ids):
 faces=Gf[idx[bound[p]:bound[p+1]]];a,b,c=Y[faces].transpose(1,0,2);u=b-a;v=c-a;w=X[i]-a;uu=np.einsum('ij,ij->i',u,u);uv=np.einsum('ij,ij->i',u,v);vv=np.einsum('ij,ij->i',v,v);wu=np.einsum('ij,ij->i',w,u);wv=np.einsum('ij,ij->i',w,v);de=uu*vv-uv*uv
 b1=np.divide(vv*wu-uv*wv,de,out=np.full_like(de,np.nan),where=de>1e-30);b2=np.divide(uu*wv-uv*wu,de,out=np.full_like(de,np.nan),where=de>1e-30);bc=np.c_[1-b1-b2,b1,b2];err=np.linalg.norm(np.einsum('ij,ijk->ik',bc,Y[faces])-X[i],axis=1);ok=(bc.min(1)>=-1e-7)&(err<=1e-8);j=np.flatnonzero(ok)
 if not len(j):skips.append(int(i));d1.append(np.nan);d2.append(np.nan);errs.append(np.nan);continue
 j=j[np.argmin(err[j])];w0=bc[j];p0=w0@pres[faces[j]];p1=w0@fresh[faces[j]];d1.append(angle(orig[i],p0));d2.append(angle(orig[i],p1));errs.append(float(err[j]))
d1=np.array(d1);d2=np.array(d2);vp=np.fromfile('research/20261231-1700/visible-parent1630.u32','<u4') if Path('research/20261231-1700/visible-parent1630.u32').exists()else np.fromfile('research/20261231-1630/visible-parent1630.u32','<u4');vis=np.isin(ids,vp)
def stat(d,m):
 v=d[m&np.isfinite(d)];return dict(count=len(v),p50=float(np.percentile(v,50)),p95=float(np.percentile(v,95)),p99=float(np.percentile(v,99)),maxDeg=float(v.max()),over5=int((v>5).sum()),over15=int((v>15).sum()))
rec=dict(scope=__doc__,removedCenters=len(removed),unresolved=len(skips),maxSourceRecoveryErrorMm=float(np.nanmax(errs)),preservedAll=stat(d1,np.ones(len(d1),bool)),recomputedAll=stat(d2,np.ones(len(d2),bool)),preservedRear=stat(d1,vis),recomputedRear=stat(d2,vis),seconds=time.time()-ts,releaseReady=False);np.savez_compressed(G/'fancompact-interpolation-angles1700.npz',removed=removed,preservedDegrees=d1,recomputedDegrees=d2,visible=vis);(G/'fancompact-interpolation1700.json').write_text(json.dumps(rec,indent=2));print(rec,flush=True)
