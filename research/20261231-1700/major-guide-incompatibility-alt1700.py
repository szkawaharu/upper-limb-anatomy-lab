"""Compare stock-lift and unchanged-weight source skin reference
necessary deviation from frozen middle 2-Lipschitz map. Neither is
medical ground truth; this only measures guide compatibility."""
from pathlib import Path
s=Path('research/20261231-1700/major-guide-incompatibility1700.py').read_text().split("dist,idx=tree.query")[0];exec(compile(s,'guide-prep','exec'))
from scipy.spatial.transform import Rotation
w=rd(R/'reference'/p['files']['weights']['name'],'<f4',p['files']['weights']['sha']);rig=pose['meta']['bones']['scapula'];tx=lambda a:Rotation.from_quat(rig['q']).apply(a-np.asarray(rig['rest'])/S)+np.asarray(rig['p'])/S;skin=X+(tx(X)-X)*w[par,None];dist,idx=tree.query(X,k=48);rows=[]
for label,g in [('stock-lift',guide),('same-original-weight-skin',skin),('rest',X)]:
 lb=np.maximum((np.linalg.norm(g[:,None,:]-B[idx],axis=2)-2*dist).max(1),0);rows.append(dict(label=label,mandatoryMinimumRMSDeviationMm=float(np.sqrt(np.mean(lb*lb))),maxMinimumDeviationMm=float(lb.max()),witnessPoints=int((lb>1e-6).sum())))
r=dict(scope=__doc__,stockVsSameWeightRawRMSMm=float(np.sqrt(np.mean(np.sum((guide-skin)**2,axis=1)))),rows=rows,releaseReady=False);(G/'major-guide-incompatibility-alt1700.json').write_text(json.dumps(r,indent=2));print(r)
