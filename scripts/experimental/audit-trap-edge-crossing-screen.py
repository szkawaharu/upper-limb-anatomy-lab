"""Fixed-pose triangle crossing diagnostics for an ordinary-renderer candidate.

Counts finite nonadjacent segment/triangle hits, not continuous motion, signed
penetration depth, neighboring shared-edge folds, or coplanar intersections.
Baseline hits stay visible in the report; they do not grant release approval.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.spatial.transform import Rotation
import trimesh
from surface_crossing_screen import screen

def posed_bone(path, transform, scale):
    bone = trimesh.load_mesh(path, process=True)
    assert bone.is_watertight and bone.is_winding_consistent
    x, y, z = np.asarray(bone.vertices).T
    rest = np.column_stack((-(x+14)*scale,1.70+(z-1341)*scale,(y+72)*scale+.08))
    pos = Rotation.from_quat(transform['q']).apply(rest-transform['rest'])+transform['p']
    return pos, np.asarray(bone.faces,dtype=np.int64)

def evaluate(row, bones):
    p=np.asarray(row['pts'],dtype=np.float64)
    f=np.asarray(row['faces'],dtype=np.int64).reshape(-1,3)
    assert np.isfinite(p).all()
    tri=p[f]
    area=np.linalg.norm(np.cross(tri[:,1]-tri[:,0],tri[:,2]-tri[:,0]),axis=1)
    self_hits, diagnostics=screen(p,f)
    output={'self':self_hits,'degenerateFaceIds':np.flatnonzero(area<=1e-14).tolist(),
            'selfScreen':diagnostics}
    for key,(q,g) in bones.items():
        hits,test=screen(np.concatenate((p,q)),np.concatenate((f,g+len(p))))
        output[key]={(a,b-len(f)) for a,b in hits if a<len(f)<=b}
        output[key+'Screen']=test
    return output

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('chart',type=Path)
    ap.add_argument('candidates',type=Path)
    ap.add_argument('bones',type=Path)
    ap.add_argument('--modes',nargs='+',default=['metricLocal','metricBroad'])
    args=ap.parse_args()
    rows=[]
    for angle in (15,90):
        orig=json.loads((args.chart/f'original-{angle}.json').read_text())
        assert orig['atlasScale']==.00555
        bones={key:posed_bone(args.bones/file,anchor,orig['atlasScale'])
               for key,file,anchor in [('clavicle','FMA13322.stl',orig['anchors']['b']),
                                       ('scapula','FMA13395.stl',orig['scapula'])]}
        base=evaluate(orig,bones)
        for mode in ('original',*args.modes):
            row=orig if mode=='original' else json.loads((args.candidates/f'{mode}-{angle}.json').read_text())
            assert all(row[k]==orig[k] for k in ('faces','anchors','scapula','atlasScale'))
            cur=base if mode=='original' else evaluate(row,bones)
            record={'angle':angle,'mode':mode,'degenerateFaceIds':cur['degenerateFaceIds'],
                    'continuousCertified':False,'coplanarCertified':False,'sharedVertexPairsExcluded':True}
            for key in ('self','clavicle','scapula'):
                new=cur[key]-base[key]
                record[key]={'hits':len(cur[key]),'new':len(new),'base':len(base[key]),
                             'sampleNewPairs':sorted(new)[:30],'screen':cur[key+'Screen']}
            rows.append(record)
            counts={k:[record[k]['hits'],record[k]['new']] for k in ('self','clavicle','scapula')}
            print('EDGE_TRIANGLE_SCREEN '+json.dumps({'angle':angle,'mode':mode,'degenerate':len(cur['degenerateFaceIds']),**counts}),flush=True)
    (args.candidates/'crossings.json').write_text(json.dumps(rows,indent=2)+'\n')

if __name__=='__main__':
    main()
