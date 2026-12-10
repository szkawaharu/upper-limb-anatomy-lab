"""Locate newly intersecting surface patches; diagnostic only, no mesh edits."""
import json
from pathlib import Path
import runpy
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components

root=Path('test-results')
read=lambda path: json.loads(path.read_text())
chart=root/'chart-frames'
results=root/'face-geometry'
mod=runpy.run_path('experiment/scripts/experimental/audit-trap-edge-crossing-screen.py')
evaluate,posed_bone=mod['evaluate'],mod['posed_bone']
output=[]
modes=('original','weightArc','smoothLane','smoothChart','axis0','axis2')
for angle in (15,90):
    variants={m:read(chart/f'{m}-{angle}.json') for m in modes}
    orig=variants['original']
    a=read(results/f'metricLocal-{angle}.json')
    b=read(results/f'faceMargin-{angle}.json')
    assert all(all(t[k]==orig[k] for k in ('faces','scapula','anchors','atlasScale'))
               for t in [a,b,*variants.values()])
    scale=orig['atlasScale']
    assert scale==.00555
    base,now,p0=np.array(a['pts']),np.array(b['pts']),np.array(orig['pts'])
    fixed=np.logical_and.reduce([np.max(np.abs(np.array(t['pts'])-p0),axis=1)<=1e-8 for t in variants.values()])
    assert np.array_equal(base[fixed],now[fixed])
    f=np.array(b['faces']).reshape(-1,3)
    bones={key:posed_bone(Path('/tmp/edge-atlas')/file,frame,scale)
           for key,file,frame in [('clavicle','FMA13322.stl',orig['anchors']['b']),
                                  ('scapula','FMA13395.stl',orig['scapula'])]}
    old,new=evaluate(a,bones),evaluate(b,bones)
    vertex_regions={k:np.array(sorted({v for q in new[k] for v in q[:(2 if k=='self' else 1)]}),dtype=int)
                    for k in ('clavicle','scapula','self')}
    def regions(idx):
        if not len(idx): return []
        fs=f[idx]
        n=len(fs)
        left=np.arange(n).repeat(3)
        vtx=fs.ravel()+n
        incidence=csr_matrix((np.ones(len(left)),(left,vtx)),shape=(n+len(now),n+len(now)))
        _,component=connected_components(incidence,directed=False)
        groups=[]
        for label in np.unique(component[:n]):
            selected=idx[component[:n]==label]
            nodes=np.unique(f[selected])
            mean=np.mean(now[nodes],axis=0)
            move=np.linalg.norm(now[nodes]-base[nodes],axis=1)/scale
            masks=[k for k,other in vertex_regions.items() if np.intersect1d(selected,other).size]
            groups.append(dict(faces=len(selected),nodes=len(nodes),fixedNodes=int(fixed[nodes].sum()),centerModelMm=(mean/scale).tolist(),
                               boundsMm=[(now[nodes].min(0)/scale).tolist(),(now[nodes].max(0)/scale).tolist()],
                               orderedVertexIds=nodes.tolist(),faceIds=selected.tolist(),sharesFacesWith=masks,
                               movementMm=dict(median=float(np.median(move)),max=float(np.max(move)))))
        return sorted(groups,key=lambda g:g['faces'],reverse=True)
    for k in ('clavicle','scapula','self'):
        hits=new[k]
        new_hits=hits-old[k]
        record=dict(angle=angle,surface=k,allPairs=len(hits),newVersusMetricLocal=len(new_hits),
                    totalFaces=int(len(vertex_regions[k])),clusters=regions(vertex_regions[k]))
        output.append(record)
        print('EDGE_PATCH '+json.dumps({**{j:v for j,v in record.items() if j!='clusters'},
              'largestClusters':[{j:v for j,v in g.items() if j not in ('orderedVertexIds','faceIds')} for g in record['clusters'][:4]]}),flush=True)
(root/'patch-report.json').write_text(json.dumps(output,indent=2)+'\n')
