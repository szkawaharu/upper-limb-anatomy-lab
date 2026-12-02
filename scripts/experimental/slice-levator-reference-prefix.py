"""Extract a prefix of a verified stored surface without modifying coordinates."""
import os,json,hashlib
from pathlib import Path
src=Path(os.environ['QA_INPUT']);out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
m=json.loads((src/'manifest.json').read_text())
assert m['schema']=='levator-stored-surface-v1' and m['experimental'] and not m['productAccepted']
assert m['pathOnly'] and m['vertexCount']==15613 and m['triangleCount']==31230
ids=m['frameIndices'];end=int(os.environ['QA_EXPECTED_END'])
assert ids==list(range(161)) and 0<end<160
assert all(f['index']==i and f['backend']=='validated-field' for i,f in enumerate(m['boneFrames'][:end+1]))
def read(meta):
    data=(src/meta['file']).read_bytes()
    assert len(data)==meta['bytes'] and hashlib.sha256(data).hexdigest()==meta['sha256']
    return data
def write(name,data):
    (out/name).write_bytes(data)
    return {'file':name,'bytes':len(data),'sha256':hashlib.sha256(data).hexdigest()}
p=read(m['positions']);tri=read(m['triangles'])
stride=m['vertexCount']*3*4
assert len(p)==stride*len(ids) and len(tri)==m['triangleCount']*3*4
m.update(frameIndices=ids[:end+1],frameControls=m['frameControls'][:end+1],boneFrames=m['boneFrames'][:end+1],positions=write('positions.f32',p[:stride*(end+1)]),triangles=write('triangles.u32',tri),exactSeamIndices=[i for i in m.get('exactSeamIndices',[]) if i<end],sourcePrefix={'originalSourceRunId':m['sourceRunId'],'originalManifestSha256':hashlib.sha256((src/'manifest.json').read_bytes()).hexdigest(),'start':0,'end':end,'coordinatesUnchanged':True})
(out/'manifest.json').write_text(json.dumps(m,indent=2)+'\n')
print('LEVATOR_PREFIX_REPORT '+json.dumps({'frames':end+1,'end':end,'coordinatesUnchanged':True,'productAccepted':False}))
