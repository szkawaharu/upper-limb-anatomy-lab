"""Source-linked middle trapezius/clavicle gap diagnostic at measured135.
Project stock source guide to canonical raw surface before testing true model
owner support, rigid scapular transport, and disjoint fine-chart support.
No reassignment, no clinical coverage claim or candidate geometry."""
from pathlib import Path
import numpy as np,json,gzip,hashlib,importlib.util
from scipy.spatial.transform import Rotation
S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();R=Path('research/20270101-1000');G=Path('../grid1400');P=G/'middle-canonical1430';W=G/'neighbor-raw1430';B=Path('/tmp/stock-component1000/reference')
m=json.load(open(P/'manifest.json'))
def rd(key,typ):
 q=m['files'][key];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,typ).reshape(q['shape'])
V=rd('canonicalSourceMm','<f8');F=rd('faces','<u4');assert len(V)==15301 and len(F)==30566
p=np.fromfile(W/'v59TrapMiddle-parent.bin','<u4');weight=np.fromfile(B/'v59TrapMiddle-weights.bin','<f4');rawOwner=weight[p]==1;C=np.fromfile(B/'v59TrapMiddle-rest.bin','<f4').reshape(-1,3).astype('f8')/S;owners=np.r_[V[rawOwner],C[weight==1]];assert rawOwner.sum()==276 and (weight==1).sum()==163
guide=json.load(gzip.open('research/20270101-0900/compact-shoulder-gap-guide0900.json.gz'));rr=[r for r in guide['shoulder']if r['muscle']=='v59TrapMiddle'];assert len(rr)==171 and all(r['bone']=='clavicle'for r in rr)
X=np.array([r['muscleSourceMm']for r in rr]);Q=np.array([r['bonePosedMm']for r in rr]);srcDist=np.array([r['originalSignedDistanceMm']for r in rr]);goal=np.array([r['softGapDiagnosticMm']for r in rr])
spec=importlib.util.spec_from_file_location('nd','research/20261231-1330/native-depth1330.py');nd=importlib.util.module_from_spec(spec);spec.loader.exec_module(nd)
with nd.Mesh(V,F)as M:d,fi,bc,flag,_=M.query(X)
assert np.all(flag==0);X0=np.einsum('ij,ijk->ik',bc,V[F[fi]])
z=np.load('research/20270101-0130/middle-shoulder-gap-b0130.npz');s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(X0,z['lo'],z['n'],4.);ownerSupport=np.unique(j[(w>1e-12)&np.isin(j,z['truePinScapula'])]);freew=(w*~np.isin(j,z['truePinScapula'])).sum(1);locked=freew<=1e-12;W0=np.einsum('ij,ijk->ik',w,z['field'][j]);rig=json.load(open('research/20270101-0630/middle-crease-d3-payload-manifest0630.json'))['rig']['135']
def tx(X,r):return Rotation.from_quat(r['q']).apply(X-np.array(r['rest'])/S)+np.array(r['p'])/S
rigid=tx(X0,rig['scapula']);cl=tx(X0,rig['clavicle']);err=np.linalg.norm(W0-rigid,axis=1);assert err[locked].max()<1e-10
quant=lambda x:np.quantile(x,[0,.1,.25,.5,.75,.9,1]).tolist() if len(x) else []
rows=[];lo=np.array([104.,320.,24.]);hi=np.array([136.,336.,44.]);assert np.all(X0>lo)and np.all(X0<hi)
medial=np.load('research/20270101-0100/middle-trap-localh2-base0100.npz');assert np.any(hi<medial['lo']) or np.any(lo>medial['lo']+2*(medial['n']-1))
inside=((owners>=lo)&(owners<=hi)).all(1)
for h in [4.,2.,1.]:
 n=((hi-lo)/h).astype(int)+1;coords=np.indices(tuple(n)).reshape(3,-1).T;onBorder=((coords==0)|(coords==n-1)).any(1);jf,wf=weights(owners[inside],lo,n,h);fix=np.union1d(np.flatnonzero(onBorder),np.unique(jf[wf>1e-12]));ix,ww=weights(X0,lo,n,h);fw=(ww*~np.isin(ix,fix)).sum(1);rows.append(dict(stepMm=h,patchNodes=len(coords),boundaryNodes=int(onBorder.sum()),ownerPointsInside=int(inside.sum()),fixedNodes=len(fix),freeNodes=len(coords)-len(fix),allGuideFullyLocked=int((fw<1e-12).sum()),fullyLockedH4NowFree=int((locked&(fw>1e-12)).sum()),fullyLockedH4NowFreeOverP25=int((locked&(fw>.25)).sum()),fullyLockedH4FreeWeightQuantiles=quant(fw[locked]),allGuideFreeWeightQuantiles=quant(fw)))
# Compare to actual D3 closest candidate distance (not same point identity),
# keyed by exact original bone source and original stock source face.
pay=Path('../grid0930/d3');dm=json.load(open(pay/'manifest.json'));r=next(x for x in dm['rows']if x['mode']=='middle-clear135' and x['kind']=='v59TrapMiddle')
def raw(k,h,t):
 b=(pay/r[k]).read_bytes();assert H(b)==r[h];return np.frombuffer(b,t).reshape(-1,3)
Y=raw('hi','highSHA','<f4').astype('f8')+raw('lo','lowSHA','<f4').astype('f8');assert H(Y.tobytes())==r['decodedSHA'];J=raw('f','facesSHA','<u4')
with nd.Mesh(Y/S,J)as M:dist,fi2,bc2,fl2,_=M.query(Q)
ok=(fl2==0)|(abs(dist)<=1e-6);diff=np.maximum(dist-goal,0)

q={'scope':__doc__,'sourceGuidePoints':len(X),'canonicalProjectionMaxAbsMm':float(abs(d).max()),'rawOwnerVertices':int(rawOwner.sum()),'virtualOwnerPoints':int((weight==1).sum()),'canonicalFaceAllRawOwners':int(rawOwner[F[fi]].all(1).sum()),'canonicalFaceSomeRawOwners':int(rawOwner[F[fi]].any(1).sum()),'H4GuideFullyLocked':int(locked.sum()),'H4LockedFullyRawOwnerFaces':int((locked&rawOwner[F[fi]].all(1)).sum()),'H4LockedSomeRawOwnerFaces':int((locked&rawOwner[F[fi]].any(1)).sum()),'H4LockedRigidScapulaErrorMaxMm':float(err[locked].max()),'H4LockedScapulaVsClavicleTransportDistanceMm':quant(np.linalg.norm(rigid[locked]-cl[locked],axis=1)),'H4LockedSourceMatchedBoneDistanceMm':quant(np.linalg.norm(W0[locked]-Q[locked],axis=1)),'D3Uncertain':int((~ok).sum()),'D3UnmetGapLocked':int((locked&ok&(diff>0)).sum()),'D3UnmetGapFree':int((~locked&ok&(diff>0)).sum()),'D3UnmetGapLockedMm':quant(diff[locked&ok]),'D3UnmetGapFreeMm':quant(diff[~locked&ok]),'patchBoundsMm':[lo.tolist(),hi.tolist()],'patchRows':rows,'releaseReady':False}
(R/'middle-owner-support1000.json').write_text(json.dumps(q,indent=2));print(json.dumps(q,indent=2))
