"""Export an audited stored float32 surface trajectory, without altering vertices.
Experimental single-path asset; never represents arbitrary joint combinations.
"""
import hashlib,json,os
from pathlib import Path
import numpy as np

src=Path(os.environ['QA_INPUT']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
files=sorted(src.glob('accepted-*-index-*.npz'))
assert files
start,end=map(int,(os.environ['QA_EXPECTED_START'],os.environ['QA_EXPECTED_END']))
step=1 if end>start else -1
assert start!=end
a=np.load(files[0]);faces=a['faces'];n=int(faces.max()+1)
assert faces.shape==(31230,3) and n==15613
frames=json.loads((src/'levator-solid-frames.json').read_text())['frames']
coords=[];indices=[];last=None
for f in files:
    d=np.load(f)
    for key in ('rest','tets','faces','fixed','classes','center'):
        assert np.array_equal(d[key],a[key]),key
    i=int(d['index']);nodes=d['nodes']
    assert np.isfinite(nodes).all() and np.array_equal(nodes,nodes.astype(np.float32).astype(np.float64))
    if indices and i==indices[-1]:
        assert np.array_equal(last,nodes)
        continue
    indices.append(i);coords.append(nodes[:n]);last=nodes.copy()
assert indices==list(range(start,end+step,step))
frameset=[frames[i] for i in indices]
assert all(f['index']==i and f['elev']==i*.375 for f,i in zip(frameset,indices))
s=frameset[0]['scale'];o=frameset[0]['sourceOrigin']
assert s>0 and all(f['scale']==s and f['sourceOrigin']==o for f in frameset)
def write(name,data):
    (out/name).write_bytes(data)
    return {'file':name,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()}
positions=np.asarray(coords,dtype='<f4')
triangles=np.asarray(faces,dtype='<u4')
manifest={'schema':'levator-stored-surface-v1','experimental':True,'productAccepted':False,
    'sourceRunId':int(os.environ['QA_SOURCE_RUN']),
    'pathOnly':True,'coordinateSystem':'centered-atlas-mm',
    'vertexCount':n,'triangleCount':len(faces),'frameIndices':indices,
    'degreesPerIndex':.375,'scale':s,'sourceOrigin':o,'center':a['center'].tolist(),
    'worldShift':[0,1.70,.08],'boneFrames':[{'index':f['index'],'plane':f['plane'],'backend':f['backend'],'bones':{k:f['bones'][k] for k in ('C1','C2','C3','C4','scapula')}} for f in frameset],
    'frameControls':[{'elev':f['elev'],'neck':f['neck']} for f in frameset],
    'positions':write('positions.f32',positions.tobytes()),
    'triangles':write('triangles.u32',triangles.tobytes())}
(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('LEVATOR_SURFACE_EXPORT '+json.dumps({'frames':len(indices),'start':start,'end':end,'bytes':positions.nbytes+triangles.nbytes}),flush=True)
