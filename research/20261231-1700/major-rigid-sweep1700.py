"""Diagnostic rigid reference sweep of raw rhomboid major at measured105.
No change of any stock source weight or new anchor. Compare rigid
trunk/scapula interpolation only as a material-feasible initial
condition for conservative bone/contact optimization, not anatomy."""
from pathlib import Path
import numpy as np,json,time
from scipy.spatial.transform import Rotation
D=Path('../grid1400');R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';S=.00555;tag='major-separate-a105-h4-1700';z=np.load(D/(tag+'.npz'));node=np.indices(tuple(z['n'])).reshape(3,-1).T*4+z['lo'];sr=json.load(open(R/'receipt.json'));k='v58RhomboidMajor';p=next(x for x in sr['source']if x['id']==k);pose=next(x for x in sr['poses']if x['angle']==105);rig=pose['meta']['bones']['scapula'];rot=Rotation.from_quat(rig['q']);rest=np.asarray(rig['rest'])/S;pos=np.asarray(rig['p'])/S;X=np.fromfile(P/f'{k}-rest64.bin','<f8').reshape(-1,3)/S;w=np.fromfile(R/'reference'/p['files']['weights']['name'],'<f4');assert not np.any((w==0)|(w==1));par=np.fromfile(P/f'{k}-parent.bin','<u4');c=np.fromfile(R/'reference'/p['files']['rest']['name'],'<f4').reshape(-1,3)/S;q=np.fromfile(R/pose['files'][k]['name'],'<f4').reshape(-1,3)/S;guide=X+q[par]-c[par];skin=X+(rot.apply(X-rest)+pos-X)*w[par,None]
rows=[]
for a in [0.,.1,.2,.3,.4,.5,.6]:
 rr=Rotation.from_rotvec(rot.as_rotvec()*a);p0=rest+a*(pos-rest);A=rr.apply(node-rest)+p0;x=rr.apply(X-rest)+p0;label=f'major-rigid{a:g}-a105-h4-1700';np.savez_compressed(D/(label+'.npz'),lo=z['lo'],n=z['n'],step=4.,field=A,referenceRotation=rr.as_matrix(),pinTrunk=np.empty(0,int),pinScapula=np.empty(0,int));rows.append(dict(tag=label,fraction=a,stockGuideRMSMm=float(np.sqrt(np.mean(np.sum((x-guide)**2,axis=1)))),weightGuideRMSMm=float(np.sqrt(np.mean(np.sum((x-skin)**2,axis=1))))))
Path('../grid1700/major-rigid-sweep1700.json').write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2));print(rows)
