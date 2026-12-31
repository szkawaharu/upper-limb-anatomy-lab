"""Guide middle-trapezius shoulder region toward *source-relative*
clavicle clearance, not forced coverage or a claimed anatomical attachment.
Witnesses are from matched prior actual beige pixels and exact source
parent surfaces. Small guide shifts only; all owner pins and bone depth
constraints remain. The medial H2 patch is unchanged."""
from pathlib import Path
import numpy as np,json,gzip,hashlib
D=Path('../grid1400');G=Path('../grid0130');R=Path('research/20270101-0100')
tag0='middle-high-a135-h4-1830-nestedguard-localbone1830-dense2';tag='middle-shoulder-base0130';P=D/(tag0+'-part');q=json.load(open(P/'receipt.json'));S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
def rd(fn,t,h):b=(P/fn).read_bytes();assert H(b)==h;return np.frombuffer(b,t).reshape(-1,3)
X=rd('middle-source-mm.bin','<f8',q['sourceMmSHA']);F=rd('middle-faces.bin','<u4',q['facesSHA']);Y=rd('middle-decoded.bin','<f8',q['decodedSHA'])/S
a=json.load(gzip.open(G/'source-relative-gap-witnesses0130.json.gz'));a=[x for x in a if x['sourceNearestMuscle']=='v59TrapMiddle' and x['bone']=='clavicle'];assert len(a)==269
z=np.load(D/(tag0+'.npz'));loc=np.load(Path('../grid0100')/'middle-trap-localh2-depth-edges0100.npz')
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
nodes=np.indices(tuple(loc['n'])).reshape(3,-1).T*loc['step']+loc['lo'];j,w=weights(nodes,z['lo'],z['n'],4.);support=np.unique(j[w>0]);fixed=np.union1d(z['pinScapula'],support)
out=[];seen={}
for x in sorted(a,key=lambda x:-x['sourceSeparationIncreaseMm']):
 f=F[x['posedMuscleFace']];b=np.array(x['posedMuscleBary']);p=b@X[f];v=b@Y[f];Q=np.array(x['bonePosedMm']);assert np.linalg.norm(v-np.array(x['posedMuscleClosestMm']))<1e-8;ray=Q-v;dist=np.linalg.norm(ray);assert dist>0
 # A proposed direction is not an anatomical attachment; stop short of bone
 # and use tiny displacement in one LP, independently enforce bone reserve.
 target=max(.4,x['sourceDistanceMm']) # no forced penetration of target bone
 avail=max(dist-target,0);d=ray/dist*min(avail,.35);k=tuple(np.floor(p/.75).astype(int))
 if k in seen:continue
 j,w=weights(p[None,:],z['lo'],z['n'],4.);freeWeight=float((w*~np.isin(j,fixed)).sum())
 if freeWeight<=1e-8 or not np.linalg.norm(d)>0:continue
 seen[k]=True;out.append(dict(source=p.tolist(),current=v.tolist(),safeDelta=d.tolist(),weight=float(min(x['sourceSeparationIncreaseMm'],5)),freeWeight=freeWeight,sourceBoneMm=x['boneSourceMm'],posedBoneMm=x['bonePosedMm'],sourceDistanceMm=x['sourceDistanceMm'],posedDistanceMm=dist,pixel=x['pixel'],yaw=x['yaw']))
rec=dict(scope=__doc__,candidate=tag,rows=out,witnessCount=len(a),guideCount=len(out),trueOwnerNodes=len(z['pinScapula']),medialH2ParentSupportNodes=len(support),fixedNodes=len(fixed),sourceBounds=[np.min([x['source']for x in out],axis=0).tolist(),np.max([x['source']for x in out],axis=0).tolist()],releaseReady=False)
(G/'middle-shoulder-guide0130.json').write_text(json.dumps(rec,indent=2));print({k:v for k,v in rec.items()if k!='rows'})
# Keep full H4 parent field; only broaden temporary pin set to keep the
# exact medial H2 child interpolant unchanged. No owner change.
kw={k:z[k]for k in z.files};kw['truePinScapula']=z['pinScapula'];kw['pinScapula']=fixed;np.savez_compressed(D/(tag+'.npz'),**kw)
