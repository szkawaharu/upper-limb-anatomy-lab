"""Internal stretch diagnostics; no geometry or acceptance changes."""
from itertools import combinations
from pathlib import Path
import json
import numpy as np
from volumetric_reference import Solid
import trap15_audit_inputs as checked

root=Path('test-results/trap15-stretch')
up,_=checked.entries(root/'anchor',root/'forward')
down,pairs=checked.return15_to14(root/'forward',root/'reverse')
retarget=checked.return15_retarget13(down,pairs,root/'reverse',root/'anchor')
assert up[0][1]['sha256']==retarget[-1][1]['sha256']
assert up[-1][1]['sha256']==down[0][1]['sha256']
geom=None
memo={}
def fit(pair):
    global geom,solid
    folder,row=pair
    path=folder/row['file']
    pin=row['sha256']
    assert path.parent==folder and row['passed'] and checked.sha(path)==pin
    if pin in memo:return memo[pin]
    with np.load(path,allow_pickle=False) as a:
        assert int(a['index'])==row['index']
        if geom is None:
            geom={k:a[k].copy() for k in ('rest','faces','tets','fixed','classes','center')}
            solid=Solid(geom['rest'],geom['tets'],geom['fixed'])
        assert all(np.array_equal(a[k],v) for k,v in geom.items())
        x=a['nodes'].astype(np.float32).astype(float)
    s=np.linalg.svd(solid.edges(x)@solid.inverse,compute_uv=False)
    assert np.isfinite(s).all()
    bad=((s<.5)|(s>2)).any(axis=1)
    assert int(bad.sum())==row['storedStretchCount']
    memo[pin]=(s,bad)
    return memo[pin]
lanes={name:{e['elev']:fit((f,e)) for f,e in items} for name,items in [('outward',up),('independent',down),('joined',retarget)]}
rest,faces,tets,fixed=(geom[k] for k in ('rest','faces','tets','fixed'))
assert len(tets)==80265 and len(faces)==46402
center=rest[tets].mean(axis=1)
surf=rest[:faces.max()+1]
unit=(center-surf.min(axis=0))/np.ptp(surf,axis=0)
edge_region=(unit[:,0]>=.75)&(unit[:,1]<=.06)
ij=tets[:,np.asarray(list(combinations(range(4),2)))]
l2=np.square(rest[ij[:,:,1]]-rest[ij[:,:,0]]).sum(axis=2)
M=solid.edges(rest)
quality=12*(np.abs(np.linalg.det(M))/2)**(2/3)/l2.sum(axis=1)
assert np.isfinite(quality).all() and quality.min()>0 and quality.max()<=1+1e-10
low=quality<=np.quantile(quality,.10)
surface=np.zeros(len(rest),dtype=bool);surface[np.unique(faces)]=True
on_surface=surface[tets].sum(axis=1)>=3
na=np.isin(tets,fixed).sum(axis=1)
def group(mask):
    return dict(total=int(mask.sum()),lowestRestQualityDecile=int((mask&low).sum()),
        shoulderSideLowerRegion=int((mask&edge_region).sum()),threeOrMoreSurfaceVertices=int((mask&on_surface).sum()),
        fixedVertexCounts=[int((mask&(na==k)).sum()) for k in range(5)])
def perf(lane):
    return {str(angle):dict(group(bad),minStretch=float(s.min()),maxStretch=float(s.max())) for angle,(s,bad) in lane.items()}
shared=sorted(lanes['outward'].keys() & lanes['independent'].keys())
comparison={}
for a in shared:
    u=lanes['outward'][a][1];d=lanes['independent'][a][1]
    comparison[str(a)]={'both':group(u&d),'outwardOnly':group(u&~d),'independentOnly':group(d&~u)}
all_bad=np.logical_or.reduce([b for lane in lanes.values() for _,b in lane.values()])
always_bad=np.logical_and.reduce([b for lane in lanes.values() for _,b in lane.values()])
s,b=lanes['outward'][15]
risk=np.maximum(.5/np.maximum(s.min(axis=1),1e-16),s.max(axis=1)/2)
ids=np.argsort(-risk,kind='stable')[:24]
rows=[dict(cell=int(i),minStretch=float(s[i].min()),maxStretch=float(s[i].max()),restQuality=float(quality[i]),
    lowerRegion=bool(edge_region[i]),fixedVertices=int(na[i]),centroidMm=center[i].tolist()) for i in ids]
report=dict(scope='internal tetrahedral stretch on saved float32 nodes, diagnostic only',
    diagnosticOnly=True,productAccepted=False,cells=len(tets),band=[.5,2.],baseline=group(np.ones(len(tets),bool)),
    byLane={name:perf(lane) for name,lane in lanes.items()},sameAngle=comparison,
    anyOutOfBand=group(all_bad),persistentAtAllPoses=group(always_bad),worstAt15=rows)
target=Path('test-results/trap15-stretch-report.json')
target.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
print('V077_TRAP15_STRETCH '+json.dumps(dict(outward13=perf(lanes['outward'])['13'],
    at15=perf(lanes['outward'])['15'],sameAngle13=comparison['13'],persistent=group(always_bad),
    union=group(all_bad),worstAt15=rows[:5])),flush=True)
