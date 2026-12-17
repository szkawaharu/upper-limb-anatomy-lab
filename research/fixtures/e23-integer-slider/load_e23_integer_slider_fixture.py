"""Decode exactly the integer-position material cage used by the browser rehearsal."""
from hashlib import sha256
from pathlib import Path
import json,lzma,numpy as np
MANIFEST='7914d1e72a06aa4ce457dbfdc501b086cbb3e9f9b5714c6565589285a9261b61'
H=lambda a:sha256(a).hexdigest()
def load(p,faces):
    p=Path(p);q=(p/'manifest.json').read_bytes();assert H(q)==MANIFEST
    m=json.loads(q);assert m['shape']==[4,23187,3] and m['planes']==[64,65,66,67] and m['elevation']==23
    assert H(np.ascontiguousarray(faces,dtype='<u4').tobytes())==m['faceSha256']
    b=[]
    for i,x in enumerate(m['parts']):
        assert x['name']==f'cage-e23-integer-slider-{i:02}.part'
        a=(p/x['name']).read_bytes();assert len(a)==x['bytes'] and H(a)==x['sha256']
        b.append(a)
    packed=b''.join(b);assert H(packed)==m['packedSha256']
    raw=lzma.decompress(packed);assert H(raw)==m['streamSha256']
    xs=np.frombuffer(raw,dtype='<u8').reshape(4,23187,3)
    material=np.bitwise_xor.accumulate(xs,axis=0)
    assert [H(v.tobytes()) for v in material]==m['shapeSha256']
    result=material.view('<f8');assert np.isfinite(result).all()
    return dict(zip(m['planes'],result)),m
if __name__=='__main__':
    p=Path('../preview-direction-motion/research/trap-preview/data/triangles.u32le')
    x,m=load('e23-integer-slider-ci-parts',np.fromfile(p,dtype='<u4').reshape(-1,3))
    for file,direction in [('e23-actual-left-adaptive/left-probe.npz',64),('e23-actual-slider-edges/right-probe.npz',67)]:
        with np.load(file,allow_pickle=False) as z:[j]=np.flatnonzero(z['axes']==direction);np.testing.assert_array_equal(x[direction],z['nodes'][j])
    print('Pinned selected poses match original material arrays',list(x))
