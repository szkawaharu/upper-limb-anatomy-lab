"""Independent rest candidate geometry, exact pins, local dense source-bone comparison."""
from pathlib import Path as P
import json,numpy as np,hashlib,vtk
from scipy.spatial.transform import Rotation
from vtk.util.numpy_support import vtk_to_numpy,numpy_to_vtk
from fixed_support1130 import Support
R=P('/tmp/v077-1100/modules');O=P('/tmp/v077-1130/stern-rest-constrained')
s=(R/'pec_shared_cone1100.py').read_text();exec(compile(s[:s.index('out={}')],'shared','exec'))
s=(R/'procedural_pair_audit0700.py').read_text();exec(compile(s[:s.index("D=P('recovery1229-0700')")],'nonadj','exec'))
q=np.load(O/'derived-stern-constrained.npz');X=q['originalMm'];Y=q['candidateMm'];F=q['faces'];I=q['majorIndices'];G=q['majorFaces'];pin=q['pin'];assert np.array_equal(X[pin],Y[pin])and np.array_equal(I[G],F[np.isin(F,I).all(1)])
affected=np.flatnonzero(norm(Y-X)>1e-10);faces=F[np.isin(F,affected).any(1)]
bary=np.array([(i/8,j/8,1-(i+j)/8)for i in range(9)for j in range(9-i)])
sample=lambda W:np.einsum('nvk,bv->nbk',W[faces],bary).reshape(-1,3);a=sample(X);b=sample(Y)
sx=Support(X[faces],np.full(len(faces),3));sy=Support(Y[faces],np.full(len(faces),3));dist=max(sx.query(b).max(),sy.query(a).max());sx.close();sy.close()
def volume(W,F):p=W-W.mean(0);return float(np.einsum('ij,ij->i',p[F[:,0]],np.cross(p[F[:,1]],p[F[:,2]])).sum()/6)
A=X[faces];B=Y[faces];n0=np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]);n1=np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]);ar=norm(n1)/norm(n0);edges=np.unique(np.sort(faces[:,[[0,1],[1,2],[2,0]]].reshape(-1,2),axis=1),axis=0);er=norm(Y[edges[:,1]]-Y[edges[:,0]])/norm(X[edges[:,1]]-X[edges[:,0]])
AT=P('/workspace/scratch/b4651699ace7/user-review-1222/2300/v7-code-fixture/dist/__trusted_atlas');s=.00555
bh=(R/'fixed_contact0530.py').read_text();exec(compile(bh[bh.index('class Bone:'):bh.index('rows=[]')],'bone helper','exec'))
identity={'q':[0,0,0,1],'p':[0,0,0],'rest':[0,0,0]}
bones=[(x,Bone(f,identity))for x,f in [('clavicle','FMA13322.stl'),('humerus','FMA23130.stl'),('scapula','FMA13395.stl')]+[(x['id'],x['file'])for x in json.load(open(R/'bone-manifest.json'))]]
br=[]
for k,bb in bones:
 aa=np.maximum(-bb.signed(a,False,margin=.6),0);cc=np.maximum(-bb.signed(b,False,margin=.6),0);d=cc-aa;br.append({'bone':k,'additionalOver.1':int((d>.1).sum()),'maxAdditionalMm':float(max(d.max(),0))})
before=enumerate_pairs(X[F],X[F],F,F,True);after=enumerate_pairs(Y[F],Y[F],F,F,True);shared=audit(Y,F);major=np.isin(F,I).all(1)
report={'sourceOriginalSha':hashlib.sha256(X.tobytes()).hexdigest(),'candidateArraySha':hashlib.sha256(Y.tobytes()).hexdigest(),'changedVertices':affected.tolist(),'maxMoveMm':float(norm(Y-X).max()),'denseSurfaceSampleDeviationMm':float(dist),'denseSamples':len(a),'originalVolumeMm3':volume(X[I],G),'candidateVolumeMm3':volume(Y[I],G),'volumeRatio':volume(Y[I],G)/volume(X[I],G),'areaRange':[float(ar.min()),float(ar.max())],'edgeRange':[float(er.min()),float(er.max())],'orientationFlips':int((np.einsum('ij,ij->i',n0,n1)<=0).sum()),'bone':br,'nonadjacentSourceTotal':len(before[0]),'candidateTotal':len(after[0]),'candidateMajor':int(sum(major[i]and major[j]for i,j in after[0])),'newNonadjacent':len(after[0]-before[0]),'newUnresolved':len(after[1]-before[1]),'sharedHits':sum(len(z.get('hits',[]))for z in shared),'sharedUnresolved':sum(len(z.get('uncertain',[]))for z in shared),'pinExact':True,'releaseReady':False}
print(json.dumps(report),flush=True);(O/'independent-receipt.json').write_text(json.dumps(report,indent=2))
