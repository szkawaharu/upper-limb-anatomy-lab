"""Join only pinned, continuous outbound geometry for reversible scrubbing."""
from pathlib import Path
import json
import numpy as np
from trap15_audit_inputs import sha

p=Path('test-results/trap15-scrub-input')
out=Path('test-results/trap15-scrub')
out.mkdir(parents=True,exist_ok=True)
def read(file,pin):
    assert sha(file)==pin,file
    return file
def view(file,dtype,shape,pin):
    return np.fromfile(read(file,pin),dtype=dtype).reshape(shape)
def load(k,angle,pin):
    folder=p/k
    report=json.loads((folder/'report.json').read_text())
    row,=[r for r in report['rows'] if r['elev']==angle and r['sha256']==pin]
    f=folder/row['file']
    assert f.parent==folder and row['passed']
    with np.load(read(f,pin),allow_pickle=False) as a:
        assert int(a['index'])==row['index']
        assert np.array_equal(a['faces'],tris)
        assert np.isfinite(a['nodes']).all()
        return np.asarray(a['nodes'][:n],dtype='<f4')

n=23187
face_pin='0cae72ca0aee75e4d6a596f043f64eb9d7280e788361014e9de33ef906413f61'
lo=json.loads(read(p/'low'/'manifest.json','2f896acc955d89f5d0d06d41f362aca7a54a722bb7ff48146c1700bb959f545d').read_text())
assert lo['schema']=='v077/outbound-validation-geometry/1' and not lo['productAccepted'] and lo['previewOnly']
assert lo['side']=='right' and lo['plane']==lo['neck']==lo['axial']==0
assert len(lo['angles'])==len(lo['provenance'])==43 and lo['angles'][0]==0 and lo['angles'][-1]==12
assert (lo['vertexCount'],lo['triangleCount'])==(n,46402)
low=view(p/'low'/'positions.f32le','<f4',(43,n,3),lo['positionsSha256'])
tris=view(p/'low'/'triangles.u32le','<u4',(46402,3),face_pin)
assert np.array_equal(low[-1],load('at12',12,'8b9d9b97cd655f02ecdd686be18c47dd341f3c952927b5f23f59616294be168a'))
assert np.array_equal(tris,view(p/'upper'/'triangles.u32le','<u4',(46402,3),face_pin))
up=json.loads((p/'upper'/'manifest.json').read_text())
assert not up['productAccepted'] and not up['ordinaryRendererVerified']
assert up['up']['angles']==[13,13.5,14,14.5,14.75,15] and up['up']['snapshotSha256']==["47ae85a34a5e04a1a3d8de4379f322dfc9e9843199c76a811e8a5c477c1d1e22","2cdc52a8cf90f75371d770a3daa37fe0d814b1b8518dec338e0600dcecde329d","d30642eaba91252b5d77fac323cd731360d16e6a3107fa472dbf3d7d64d9548f","b989321ff8e1f988b34e0f605430014de21542007935b85ece501e1e3dbbd1c5","e4d298447816c0535a3edd83978887dfd6b876d5540901fe6ef6182a8d108c3b","5b84d7e7f84a7b6e205fb05c936ee48b0075653aab04a8785b465a379cae1040"]
high=view(p/'upper'/'outbound.f32le','<f4',(6,n,3),'01e09ed62f911dcd999496b364f44935c74fbc3b0bbb52acf167c45abc202e1f')
middle=[(12.125,'at12125',47934815998,'323b81c90b338d043928d2647ceeb7ccc757fb636cd3f4898b2966fe27ce4feb'),
        (12.25,'at1225',47954272841,'5d665488de75dcc24bf9df4a000edd89ebb90da8d52eaeef43c6552f7bc4b365'),
        (12.5,'at13',47979225194,'714d057048ef4e32a66b9c954577900a29fbbb65c2df547ffb9916f13429317f')]
assert np.array_equal(load('at13',13,up['up']['snapshotSha256'][0]),high[0])
packed=np.concatenate((low,np.stack([load(k,angle,pin) for angle,k,_,pin in middle]),high))
angles=lo['angles']+[m[0] for m in middle]+up['up']['angles']
assert len(angles)==len(packed)==52 and all(a<b for a,b in zip(angles,angles[1:])) and angles[-1]==15
assert np.isfinite(packed).all()
pos=out/'positions.f32le'; idx=out/'triangles.u32le'
packed.tofile(pos); tris.tofile(idx)
assert np.array_equal(np.fromfile(pos,dtype='<f4').reshape(packed.shape),packed)
assert np.array_equal(np.fromfile(idx,dtype='<u4').reshape(tris.shape),tris)
provenance=lo['provenance']+[dict(runId=id,snapshotSha256=pin) for _,_,id,pin in middle]
provenance+=[dict(runId=48308209010,snapshotSha256=pin) for pin in up['up']['snapshotSha256']]
manifest=dict(lo,angles=angles,provenance=provenance,positionsSha256=sha(pos),trianglesSha256=sha(idx),
    numericAudits=list(dict.fromkeys(lo['numericAudits']+[47944872645,47962920611,47990770780,48024910041,47979225194,48094261381,48131255719,48160514851,48191779804,48217416297,48240272151,48252699735,48266187161,48282012779,48292172650,48307805316])),
    interaction='single fixed shape lane in both directions, no path switch at reversal',ordinaryRendererVerified=False)
(out/'manifest.json').write_text(json.dumps(manifest,indent=2,allow_nan=False)+'\n')
print('V077_OUTBOUND_15 '+json.dumps(dict(frames=len(angles),endpoint=angles[-1],
    manifestSha256=sha(out/'manifest.json'),positionsSha256=sha(pos),trianglesSha256=sha(idx))),flush=True)
