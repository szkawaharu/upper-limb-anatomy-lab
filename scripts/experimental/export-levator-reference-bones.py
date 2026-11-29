"""Export the exact source bone triangles used by the contact audit.
The viewer applies the already stored rigid bone transforms, not a new fit.
"""
import hashlib,json,os,struct,urllib.request
from pathlib import Path
import numpy as np
out=Path(os.environ['QA_OUTPUT']);out.mkdir(parents=True,exist_ok=True)
evidence=json.loads(Path('docs/validation/v076/levator-attachment-surfaces.json').read_text())
url='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/2c83c698788cff57f6317bddcf712e7acfbea7d8/assets/BodyParts3D_data/stl/'
keys={'C1':'FMA12519.stl','C2':'FMA12520.stl','C3':'FMA12521.stl','C4':'FMA12522.stl','scapula':'FMA13395.stl'}
cache=Path(os.environ.get('ATLAS_CACHE','/tmp/upper-limb-atlas'));cache.mkdir(parents=True,exist_ok=True)
def sha(b):return hashlib.sha256(b).hexdigest()
dtype=np.dtype([('normal','<f4',(3,)),('vertices','<f4',(3,3)),('attribute','<u2')])
assert dtype.itemsize==50
rows=[]
for key,file in keys.items():
    ref=next(x for x in evidence['sources'] if x['file']==file)
    path=cache/file
    if not path.exists():
        with urllib.request.urlopen(url+file,timeout=120) as f:path.write_bytes(f.read())
    data=path.read_bytes()
    assert sha(data)==ref['sha256'] and len(data)==ref['bytes']
    n=struct.unpack_from('<I',data,80)[0]
    assert n==ref['faces'] and len(data)==84+50*n
    vertices=np.frombuffer(data,dtype=dtype,offset=84)['vertices'].astype('<f4',copy=True)
    assert vertices.shape==(n,3,3) and np.isfinite(vertices).all()
    buf=vertices.tobytes();name=key+'.f32';(out/name).write_bytes(buf)
    rows.append({'key':key,'sourceFile':file,'sourceSha256':ref['sha256'],'triangles':n,'file':name,'sha256':sha(buf),'bytes':len(buf)})
report={'schema':'levator-reference-bones-v1','coordinateSystem':'atlas-mm','sourceRevision':'2c83c698788cff57f6317bddcf712e7acfbea7d8','experimental':True,'productAccepted':False,'bones':rows}
(out/'bones.json').write_text(json.dumps(report,indent=2)+'\n')
print('LEVATOR_REFERENCE_BONES_REPORT '+json.dumps({'bones':len(rows),'triangles':sum(x['triangles'] for x in rows),'bytes':sum(x['bytes'] for x in rows),'sourceHashesVerified':True,'productAccepted':False}),flush=True)
