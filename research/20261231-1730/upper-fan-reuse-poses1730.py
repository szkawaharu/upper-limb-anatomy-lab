"""Exact H24 source partition fan topology derived at 105 and reused
unchanged on four other existing independently checked fields (45/75/
130/132). Retain high/low position bytes and all original source points,
same source parents and tetra subdivision; shape/contact audits do not
indicate real-device or continuous pose acceptance."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid1730');H=lambda b:hashlib.sha256(b).hexdigest();P=D/'trap-intermediate-105-fancompact1730-part'
rr=json.load(open(P/'receipt.json'));ids=np.load(G/'upper-fan-remap1730.npz')['keptOriginalVertexIds'];n0=len(np.fromfile(D/'trap/trap-owner.u8','u1'));assert np.array_equal(ids[:n0],np.arange(n0))
def read(p,n,t,sha):
 b=(p/f'trap-{n}.bin').read_bytes();assert H(b)==sha;return np.frombuffer(b,t).reshape(-1,3)
F=read(P,'faces','<u4',rr['facesSHA']);X=read(P,'source-mm','<f8',rr['sourceMmSHA']);pa=np.fromfile(P/'trap-parents.bin','<u4');assert H(pa.tobytes())==rr['parentSHA'];norm=lambda a:np.linalg.norm(a,axis=-1);A=X[F];sa=norm(np.cross(A[:,1]-A[:,0],A[:,2]-A[:,0]));E0=norm(A-A[:,[1,2,0]])
rows=[]
for angle in [45,75,130,132]:
 mode=f'trap-intermediate-{angle}-1500';p=D/(mode+'-part');out=D/(f'trap-intermediate-{angle}-fancompact1730-part');out.mkdir(exist_ok=True);r=json.load(open(p/'receipt.json'))
 assert r['ownerFloat32Exact']and r['edgeViolations']==r['areaViolations']==0 and r['sourceSHA']==rr['sourceSHA']and r['sourceParents']==rr['sourceParents']
 original=read(p,'source-mm','<f8',r['sourceMmSHA']);assert np.array_equal(original[ids],X);assert r['facesSHA']==json.load(open(D/'trap-intermediate-105-1500-rayfit1530-part/receipt.json'))['facesSHA']
 hi=read(p,'hi','<f4',r['highSHA'])[ids];lo=read(p,'lo','<f4',r['lowSHA'])[ids];v=read(p,'decoded','<f8',r['decodedSHA'])[ids];assert np.array_equal(hi.astype(float)+lo.astype(float),v)
 B=(v/.00555)[F];va=norm(np.cross(B[:,1]-B[:,0],B[:,2]-B[:,0]));E1=norm(B-B[:,[1,2,0]]);er=E1/E0;ar=va/sa;assert np.all(E0>0)and np.all(sa>0)and np.all(va>0)
 q={**r,'scope':__doc__,'mode':out.name.removesuffix('-part'),'oldMode':mode,'vertices':len(v),'childFaces':len(F),'highSHA':H(hi.tobytes()),'lowSHA':H(lo.tobytes()),'decodedSHA':H(v.tobytes()),'facesSHA':rr['facesSHA'],'parentSHA':rr['parentSHA'],'sourceMmSHA':rr['sourceMmSHA'],'edgeViolations':int(((er<.5)|(er>2)).sum()),'areaViolations':int(((ar<.5)|(ar>2)).sum()),'minEdgeRatio':float(er.min()),'maxEdgeRatio':float(er.max()),'minAreaRatio':float(ar.min()),'maxAreaRatio':float(ar.max()),'allOriginalParentCoverage':True,'retainedVertexHighLowByteIdentical':True,'exactAreaConserved':True,'releaseReady':False}
 for n,u in [('hi',hi),('lo',lo),('decoded',v),('faces',F),('source-mm',X),('parents',pa)]:u.tofile(out/f'trap-{n}.bin')
 (out/'receipt.json').write_text(json.dumps(q,indent=2));rows.append(q);print(angle,q['edgeViolations'],q['areaViolations'],q['decodedSHA'],flush=True)
(G/'upper-fan-reuse-poses1730.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2))
