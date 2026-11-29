"""Check neutral-return residual against original material rest geometry.
No snapping or overwriting the independently computed return solution.
"""
import json,os
from pathlib import Path
import numpy as np
from volumetric_reference import Solid
a=np.load(os.environ['QA_NEUTRAL'])
assert int(a['index'])==0
rest,nodes=a['rest'],a['nodes']
assert rest.shape==nodes.shape and np.isfinite(nodes).all()
solid=Solid(rest,a['tets'],a['fixed'])
n=int(a['faces'].max()+1)
delta=np.linalg.norm(nodes-rest,axis=1)
j=np.linalg.det(solid.edges(nodes)@solid.inverse)
report={'index':0,'nodes':len(nodes),'surfaceVertices':n,
        'maxNodeReturnErrorMm':float(delta.max()),
        'rmsNodeReturnErrorMm':float(np.sqrt(np.mean(delta**2))),
        'maxSurfaceReturnErrorMm':float(delta[:n].max()),
        'rmsSurfaceReturnErrorMm':float(np.sqrt(np.mean(delta[:n]**2))),
        'worstNode':int(delta.argmax()),'worstSurfaceVertex':int(delta[:n].argmax()),
        'maxFixedReturnErrorMm':float(delta[a['fixed']].max()),
        'JRange':[float(j.min()),float(j.max())],
        'volumeGuardPassed':bool(np.all((j>=.95)&(j<=1.05))),
        'exactRestGeometry':bool(np.array_equal(nodes,rest)),
        'returnEngineeringGuardMm':.1,
        'returnGuardPassed':bool(delta.max()<=.1),
        'productAccepted':False}
out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
(out/'report.json').write_text(json.dumps(report,indent=2)+'\n')
print('LEVATOR_NEUTRAL_RETURN_REPORT '+json.dumps(report),flush=True)
assert report['volumeGuardPassed'] and report['returnGuardPassed']
