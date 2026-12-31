"""Read-only support feasibility of H1 subpatch nested inside the
verified H2 cube at dense clavicle residuals. Preserve outer H2 map
and all original true owner equations; no release claim."""
from pathlib import Path
import numpy as np,json,hashlib
D=Path('../grid1400');G=Path('../grid1500');A=Path('../grid1600');R=Path('/tmp/stock-component1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
z=np.load(G/'middle-last-local-h2-1600.npz');q=np.load(A/'dense-h2-clavicle-patchguard-H2.npz');p=q['sourceMm'];lo=np.maximum(z['lo'],np.floor(p.min(0)/2)*2-4);hi=np.minimum(z['lo']+(z['n']-1)*2,np.ceil(p.max(0)/2)*2+4);n=(hi-lo).astype(int)+1;node=np.indices(tuple(n)).reshape(3,-1).T+lo
j,w=weights(node,z['lo'],z['n'],2.);I=np.einsum('ij,ijk->ik',w,z['field'][j]);assert np.array_equal(w*2,np.rint(w*2));boundary=np.flatnonzero(((node==lo)|(node==hi)).any(1))
sr=json.load(open(R/'receipt.json'));st=next(x for x in sr['source']if x['id']=='v59TrapMiddle');w0=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');parent=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-parent.bin','<u4');X=np.fromfile(D/'middle-canonical1430/canonical-mm.f64','<f8').reshape(-1,3);V=np.fromfile(R/'reference'/st['files']['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;O=np.r_[X[w0[parent]==1],V[w0==1]];inside=((O>=lo)&(O<=hi)).all(1);oj,ow=weights(O[inside],lo,n,1.);fixed=np.unique(np.r_[boundary,oj[ow>1e-12]]);j,w=weights(p,lo,n,1.);free=(w*~np.isin(j,fixed)).sum(1)
r=dict(scope=__doc__,seed='middle-last-local-h2-1600',lo=lo.tolist(),hi=hi.tolist(),dims=n.tolist(),nodes=len(node),boundaryNodes=len(boundary),ownerRows=int(inside.sum()),fixedNodes=len(fixed),adverseSamples=len(p),fullyStrongFixed=int((free<1e-12).sum()),minFree=float(free.min()),maxFree=float(free.max()),freePercentiles=np.percentile(free,[0,10,25,50,75,90,100]).tolist(),releaseReady=False)
f=G/'middle-dense-h1-warm1630.npz';np.savez_compressed(f,lo=lo,n=n,step=1.,field=I,referenceRotation=z['referenceRotation'],fixed=fixed,free=np.setdiff1d(np.arange(len(node)),fixed),base=I);(G/'middle-dense-h1-warm1630.json').write_text(json.dumps(r,indent=2));print(r,flush=True)
