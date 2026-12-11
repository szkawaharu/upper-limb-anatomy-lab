"""Size-bounded playback inputs, copied only into the test renderer."""
import json,hashlib
from pathlib import Path
import numpy as np
from material_pose import material_to_world
r=Path('test-results')
rd=lambda p:json.loads(p.read_text())
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
grid=r/'wide-rig/targets.json'
gs='264776596c2954b30cc36d5d52232feb25e260773a65da53a0124e54e77d912f'
assert sha(grid)==gs
poses=rd(grid)['poses'][:39]
deg=[q['elev'] for q in poses]
assert deg==[30+i/2 for i in range(39)]
o=r/'outbound/bridge-16-30-outbound.npz'
m=r/'previous/30-41-outbound-overlay.npz'

v=rd(r/'verified/swept-485-to-49.json')
manifest=rd(r/'extension/wide-study.json')
assert manifest['file']=='45-52-staged.npz' and manifest['lastDegree']==49
assert v['frameGridSha256']==gs and v['allAssignedIntervalsPassed'] and v['rows'][0]['angles']==[48.5,49]
ext=r/'extension'/manifest['file']
previous=r/'patched-through-45/41-45-outbound-patched.npz'
assert sha(ext)==v['shapesSha256']==manifest['sha256']
assert sha(previous)=='7b32ffb377748030e434f535647bebdc64543ea0849e8fbd39f568fe77d2a940'
ret=r/'return-closure/closed-early-quintic.npz'
assert sha(o)=='db0984808a47fe7cf5551ebb9c651a3b826bdf127eefb8bd5ebe722505bf6e36'
assert sha(m)=='992d4a162106e4c07515609829549644b4d72a26da603a57ecc221e70440905f'
assert sha(ret)=='58bf35a9c570b6c29f516c1e726f9ca18b0168dcb2a3ae58cfd5d68e3c643743'
with np.load(r/'pilot/reference/cage.npz',allow_pickle=False) as cage:
    faces=cage['sourceFaces']; center=cage['centerWorld']; scale=float(cage['worldUnitsPerMm'])
def get(p,angles):
    with np.load(p,allow_pickle=False) as z:
        assert np.array_equal(z['faces'],faces) and np.array_equal(z['angles'],angles)
        return z['nodes'][:,:23187].copy()
lower=get(o,[16+i/2 for i in range(29)])
back=get(ret,[30-i/2 for i in range(29)])
mid=get(m,deg[:23]); hi=get(previous,deg[22:31]); top_path=get(ext,deg[30:])
assert np.array_equal(lower[-1],mid[0]) and np.array_equal(back[0],mid[0]) and np.array_equal(mid[-1],hi[0]) and np.array_equal(hi[-1],top_path[0])
Z=np.concatenate((mid,hi[1:],top_path[1:]))
assert len(faces)==46402 and len(Z[0])==23187 and scale==.00555
# The 29.5 rig pose is needed at both sides of the 30 degree splice.
g0=r/'lower-rig/targets.json'
assert sha(g0)=='a4734308b2cf732aa4f720789166e7b16f54984badc620bcb4a34444368608bd'
lo=rd(g0)['poses'][-2]; assert lo['elev']==29.5
qgrid=r/'quarter-rig/targets.json'
qh='be5c21145a878cd3978327de6cb6fffaba002546eb7af6ed026849c65346b871'
assert sha(qgrid)==qh
qp={b['elev']:b for b in rd(qgrid)['poses'][16:33]}
qm=rd(r/'quarter-extension/wide-study.json')
qc=rd(r/'quarter-verified/swept-49-to-50.json')
qsh=r/'quarter-extension'/qm['file']
assert qm['lastDegree']==50 and qm['file']=='45-52-slacklp.npz' and sha(qsh)==qm['sha256']==qc['shapesSha256']
assert qm['gridSha256']==qc['frameGridSha256']==qh and qc['allAssignedIntervalsPassed']
Q=get(qsh,[45,45.5,46,46.5,47,47.5,48,48.5,49,49.25,49.5,49.75,50])
assert np.array_equal(Q[8],Z[-1])
extra={e:Q[k] for k,e in enumerate((49,49.25,49.5,49.75,50),8)}
am=rd(r/'adapt-extension/wide-study.json')
ac=rd(r/'adapt-verified/swept-50-to-52.json')
ash=r/'adapt-extension'/am['file']
assert am['lastDegree']==52 and am['file']=='45-52-adaptive-patch.npz' and sha(ash)==am['sha256']==ac['shapesSha256']
assert am['gridSha256']==ac['frameGridSha256']==qh and ac['allAssignedIntervalsPassed']
base_angles=[45,45.5,46,46.5,47,47.5,48,48.5,49,49.25,49.5,49.75,50]
top_angles=[50.25+i/4 for i in range(8)]
A=get(ash,base_angles+top_angles)
assert np.array_equal(A[:len(base_angles)],Q)
extra.update({e:A[k] for k,e in enumerate(top_angles,len(base_angles))})
previous_angles=base_angles+top_angles
def pinned(folder,cert,filename,last,angles,prior_nodes):
    mm=rd(r/f'{folder}/wide-study.json')
    cc=rd(r/cert)
    npz=r/folder/mm['file']
    assert mm['lastDegree']==last and mm['file']==filename and sha(npz)==mm['sha256']==cc['shapesSha256']
    assert mm['gridSha256']==cc['frameGridSha256']==qh and cc['allAssignedIntervalsPassed']
    arr=get(npz,angles)
    assert np.array_equal(arr[:len(prior_nodes)],prior_nodes)
    return arr
tail=[52.25,52.5,52.75]
B=pinned('tail-5275','verified-5275/swept-52-to-5275.json','45-56-adaptive-patch.npz',52.75,previous_angles+tail,A)
C=pinned('tail-53','verified-53/swept-5275-to-53.json','45-56-responsive-patch.npz',53,previous_angles+tail+[53],B)
extra.update({e:C[k] for k,e in enumerate(tail+[53],len(previous_angles))})
eg=r/'eighth-rig/targets.json'
eh='6d989c46e2e6ecf53d5472fa8c6e00971801d595bd329972e8abf1f927017f61'
assert sha(eg)==eh
ep={p['elev']:p for p in rd(eg)['poses'][64:69]}
assert list(ep)==[53,53.125,53.25,53.375,53.5]
m0=rd(r/'upper-source/wide-study.json')
m1=rd(r/'witness/wide-study.json')
p0=r/'upper-source'/m0['file']; p1=r/'witness'/m1['file']
assert m0['file']=='45-56-face-guard.npz' and m1['file']=='45-56-moving-witness.npz'
assert m0['lastDegree']==53.375 and m1['lastDegree']==53.5 and m0['gridSha256']==m1['gridSha256']==eh
assert sha(p0)==m0['sha256']==m1['inheritedShapeSha256'] and sha(p1)==m1['sha256']
sub=[53.125,53.25,53.375,53.5]
upper_angles=previous_angles+tail+[53]+sub
U=get(p0,upper_angles[:-1]); V=get(p1,upper_angles)
assert np.array_equal(U[:len(C)],C) and np.array_equal(V[:len(U)],U)
extra.update({e:V[k] for k,e in enumerate(sub,len(U)-3)})
seq=[]
top=faces.ravel().tolist()
steps=(29.5,30,45,49,50.25,52,52.5,52.75,53,*sub)
for branch,angles in [('out',steps),('back',steps[::-1])]:
    for i,elev in enumerate(angles):
        if elev==29.5:
            z=lower[-2] if branch=='out' else back[1]; pose=lo
        elif elev>53:
            z=extra[elev]; pose=ep[elev]
        elif elev>49:
            z=extra[elev]; pose=qp[elev]
        else:
            j=deg.index(elev); z=Z[j]; pose=poses[j]
        world=material_to_world(z.astype('f4').astype(float),pose,center,scale)
        assert np.isfinite(world).all()
        key=f'{branch}-{i}'
        q=dict(id=key,angle=elev,branch=branch,sha256=hashlib.sha256(np.ascontiguousarray(world,dtype='<f8').tobytes()).hexdigest())
        seq.append(q)
        (r/f'trajectory-{key}.json').write_text(json.dumps({**q,'pts':world.tolist(),'faces':top},separators=(',',':')))
assert seq[len(steps)-1]['sha256']==seq[len(steps)]['sha256']
(r/'trajectory.json').write_text(json.dumps(seq))
