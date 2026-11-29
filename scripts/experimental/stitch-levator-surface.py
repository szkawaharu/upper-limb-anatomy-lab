"""Join independently audited surface segments without changing any samples.
Duplicate boundary frames must agree bit for bit, not just within tolerance.
"""
import os,json,hashlib
from pathlib import Path
import numpy as np
src=Path(os.environ['QA_INPUT']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
segments=json.loads(os.environ['QA_SEGMENTS'])
start,end=map(int,(os.environ['QA_EXPECTED_START'],os.environ['QA_EXPECTED_END']))
step=1 if end>start else -1
assert len(segments)>1 and start!=end
indices=[];positions=[];controls=[];boneframes=[];seams=[];reference=None;tri=None;provenance=[]
def read(root,meta):
    data=(root/meta['file']).read_bytes()
    assert len(data)==meta['bytes'] and hashlib.sha256(data).hexdigest()==meta['sha256']
    return data
for entry in segments:
    name=entry if isinstance(entry,str) else entry['name']
    reverse=False if isinstance(entry,str) else entry.get('reverse',False)
    assert isinstance(reverse,bool)
    root=src/name;m=json.loads((root/'manifest.json').read_text())
    assert m['schema']=='levator-stored-surface-v1' and m['pathOnly'] and m['experimental'] and not m['productAccepted']
    ids=m['frameIndices'];source_step=-step if reverse else step
    assert len(ids)>=2 and ids==list(range(ids[0],ids[-1]+source_step,source_step))
    raw=read(root,m['positions']);f=read(root,m['triangles'])
    p=np.frombuffer(raw,dtype='<f4').reshape(len(ids),m['vertexCount'],3)
    assert np.isfinite(p).all()
    assert [f['index'] for f in m['boneFrames']]==ids
    provenance.append({'name':name,'sourceRunId':m['sourceRunId'],'sourceStart':ids[0],'sourceEnd':ids[-1],'reversedForPlayback':reverse})
    if reverse:
        ids=ids[::-1];p=p[::-1];m={**m,'frameControls':m['frameControls'][::-1],'boneFrames':m['boneFrames'][::-1]}
    if reference is None:
        reference=m;tri=f;offset=0
    else:
        for key in ['schema','coordinateSystem','vertexCount','triangleCount','degreesPerIndex','scale','sourceOrigin','center','worldShift']:
            assert m[key]==reference[key],key
        assert f==tri,'topology mismatch'
        assert ids[0]==indices[-1] and m['frameControls'][0]==controls[-1],'boundary mismatch'
        assert m['boneFrames'][0]==boneframes[-1],'bone frame seam mismatch'
        assert p[0].tobytes()==positions[-1].tobytes(),'boundary coordinates differ'
        seams.append(ids[0]);offset=1
    assert [f['index'] for f in m['boneFrames']]==ids
    indices.extend(ids[offset:]);controls.extend(m['frameControls'][offset:]);boneframes.extend(m['boneFrames'][offset:]);positions.extend(p[offset:])
assert indices==list(range(start,end+step,step))
def write(name,data):
    (out/name).write_bytes(data)
    return {'file':name,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()}
m={**reference,'frameIndices':indices,'frameControls':controls,'boneFrames':boneframes,
    'sourceRunId':int(os.environ['QA_SOURCE_RUN']),'sourceSegments':segments,'segmentProvenance':provenance,'referencePathOnly':True,
    'exactSeamIndices':seams,'positions':write('positions.f32',np.asarray(positions,dtype='<f4').tobytes()),
    'triangles':write('triangles.u32',tri)}
(out/'manifest.json').write_text(json.dumps(m,indent=2)+'\n')
print('LEVATOR_STITCH_REPORT '+json.dumps({'frames':len(indices),'start':start,'end':end,'seams':seams,'exactSeams':True,'bytes':m['positions']['bytes']+m['triangles']['bytes'],'productAccepted':False}),flush=True)
