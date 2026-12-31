"""Independent retained-vertex identity and split shape of reduced common
H12 source topology at actual selected field. Exact source re-triangulation
only removes unshared interior fan points within each verified parent/tet.
Contact and actual visibility/normal quality must still be checked."""
from pathlib import Path
import numpy as np,json,hashlib,sys
W=Path('../grid1230');P=Path('../grid1200');A=W/'ear-common-h12';Q=json.load(open(A/'ear-common.json'));z=np.load(A/'ear-common.npz');M=np.load(A/'retained-map.npy');H=lambda b:hashlib.sha256(b).hexdigest()
assert H(M.tobytes())==Q['retainedMapSHA'] and H(z['faces'].tobytes())==Q['facesSHA'] and H(z['parent'].tobytes())==Q['parentsSHA'] and H(z['tet'].tobytes())==Q['tetSHA']
source=np.load(P/'partition-h12-p000/common-source-partition1200.npz');assert np.array_equal(z['source'],source['source'][M]);n0=Q['originalSourceVerticesRetained'];assert np.array_equal(M[:n0],np.arange(n0))
F=z['faces'];pa=z['parent'];N=lambda a:np.linalg.norm(a,axis=-1)
def normal(x,f):
 n=np.cross(x[f[:,1]]-x[f[:,0]],x[f[:,2]]-x[f[:,0]]);a=np.zeros_like(x)
 for j in range(3):np.add.at(a,f[:,j],n)
 return a/np.maximum(N(a)[:,None],1e-300)
for mode in ['fixed','slide']:
 label=f'{sys.argv[1]}-{mode}-h12-p000-w{sys.argv[2]}';D=P/(label+'-part');q=json.load(open(D/'receipt.json'));assert q['facesSHA']==Q['baseMixedFacesSHA'] and q['exactSourceChildTetraCoverage'] and q['ownerFloat32Exact'] and not(q['edgeViolations']or q['areaViolations'])
 dest=P/('ear'+label+'-part');dest.mkdir(exist_ok=True);X0=np.fromfile(D/f'{mode}-source-mm.bin','<f8').reshape(-1,3);Y0=np.fromfile(D/f'{mode}-decoded.bin','<f8').reshape(-1,3);assert H(X0.tobytes())==q['sourceMmSHA'] and H(Y0.tobytes())==q['decodedSHA']
 X=X0[M];Y=Y0[M];hi=np.fromfile(D/f'{mode}-hi.bin','<f4').reshape(-1,3)[M];lo=np.fromfile(D/f'{mode}-lo.bin','<f4').reshape(-1,3)[M];assert np.array_equal(hi.astype(float)+lo.astype(float),Y)
 A0=X[F];B0=(Y/.00555)[F];sa=N(np.cross(A0[:,1]-A0[:,0],A0[:,2]-A0[:,0]));va=N(np.cross(B0[:,1]-B0[:,0],B0[:,2]-B0[:,0]));e0=N(A0-A0[:,[1,2,0]]);e1=N(B0-B0[:,[1,2,0]]);er=np.divide(e1,e0,out=np.ones_like(e1),where=e0>0);ar=np.divide(va,sa,out=np.ones_like(sa),where=sa>0);bad=(er<.5)|(er>2);badA=(ar<.5)|(ar>2)
 na=normal(Y0,source['faces'])[M];nb=normal(Y,F);ang=np.degrees(np.arccos(np.clip(np.einsum('ij,ij->i',na,nb),-1,1)))
 for name,v in [('hi',hi),('lo',lo),('decoded',Y),('source-mm',X),('faces',F),('parents',pa)]:v.tofile(dest/f'{mode}-{name}.bin')
 row={'group':0,'childFaces':len(F),'sourceRoundedDegenerate':int((sa==0).sum()),'posedRoundedDegenerate':int((va==0).sum()),'edgeViolations':int(bad.sum()),'areaViolations':int(badA.sum()),'minEdgeRatio':float(er.min()),'maxEdgeRatio':float(er.max()),'minAreaRatio':float(ar.min()),'maxAreaRatio':float(ar.max())}
 rec={'scope':__doc__,'mode':mode,'sourceSHA':q['sourceSHA'],'facesSHA':H(F.tobytes()),'parentSHA':H(pa.tobytes()),'highSHA':H(hi.tobytes()),'lowSHA':H(lo.tobytes()),'decodedSHA':H(Y.tobytes()),'sourceMmSHA':H(X.tobytes()),'sourceParents':len(np.unique(pa)),'vertices':len(X),'childFaces':len(F),'sourceClosedEdgeIncidence2':True,'ownerFloat32Exact':True,'allSourceSeamsDecodedExact':True,'exactSourceChildTetraCoverage':True,'allMaterialChildCellsCovered':True,'retainedVertexSplitExact':True,'normalAngleMedianDeg':float(np.median(ang)),'normalAngleP95Deg':float(np.quantile(ang,.95)),'normalAngleMaxDeg':float(ang.max()),'normalAngleOver5Deg':int((ang>5).sum()),'rows':[row],'edgeViolations':int(bad.sum()),'areaViolations':int(badA.sum()),'releaseReady':False}
 (dest/'receipt.json').write_text(json.dumps(rec,indent=2));print(label,len(Y),len(F),rec['edgeViolations'],rec['areaViolations'],rec['normalAngleP95Deg'],flush=True)
