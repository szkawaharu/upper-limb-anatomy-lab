"""Verify original raw and virtual coarse scapular owner Float32 identity
and that every true supporting grid node remains exact."""
from pathlib import Path
import numpy as np,json,sys,hashlib
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid0100');R=Path('/tmp/stock-midpoint0030');S=.00555;tag=sys.argv[1];z=np.load(D/(tag+'.npz'));sr=json.load(open(R/'receipt.json'));st=next(x for x in sr['source']if x['id']=='v59TrapMiddle');w=np.fromfile(R/'reference'/st['files']['weights']['name'],'<f4');parent=np.fromfile(D/'neighbor-raw1430/v59TrapMiddle-parent.bin','<u4');raw=np.fromfile(D/'middle-canonical1430/canonical-mm.f64','<f8').reshape(-1,3);V=np.fromfile(R/'reference'/st['files']['rest']['name'],'<f4').reshape(-1,3).astype(float)/S;s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
q=next(x['meta']['bones']['scapula']for x in sr['poses']if x['angle']==135);rot=Rotation.from_quat(q['q']);tx=lambda a:rot.apply(a-np.array(q['rest'])/S)+np.array(q['p'])/S
rows=[]
for name,X in [('raw',raw[w[parent]==1]),('virtual',V[w==1])]:
 j,v=weights(X,z['lo'],z['n'],float(z['step']));a=np.einsum('ij,ijk->ik',v,z['field'][j]);b=tx(X);support=np.unique(j[v>1e-12]);assert np.isin(support,z['pinScapula']).all() and np.array_equal((a*S).astype('<f4'),(b*S).astype('<f4'))
 rows.append(dict(kind=name,ownerPoints=len(X),ownerSupportNodes=len(support),roundedFloat32Exact=True,maxDoubleErrorMm=float(abs(a-b).max(initial=0))))
nodes=np.indices(tuple(z['n'])).reshape(3,-1).T*float(z['step'])+z['lo'];p=z['pinScapula'];assert np.max(abs(z['field'][p]-tx(nodes[p])))<1e-10
out=dict(scope=__doc__,tag=tag,allOwnerNodes=len(p),allExact=True,rows=rows,releaseReady=False);(G/(tag+'-virtual-owner0100.json')).write_text(json.dumps(out,indent=2));print(out)
