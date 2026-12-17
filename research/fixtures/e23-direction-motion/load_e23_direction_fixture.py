"""Decode the exact 17 certified poses, using the archived plane-66 anchor."""
from pathlib import Path
from hashlib import sha256
import gzip,json,lzma
import numpy as np
SOURCE_SHA='06976e18854acfe15b027e21d569defa97eec79e0b57cb92c16a632a74619d31'
P65='5d45f1bd825c386d49c2a8165b48d7efbbefc6a1936285a1bf84b88c8ff83cf8'
P66='ad98ca12843ba5e40a4809f23f862c9024768e2e7b5f3edea788b5fdea3c17bd'
OLD_STREAM='45b65508ef428c1fd6bd6c6c1a350b06b5299c768d4966036e998f032ab0d707'
H=lambda b:sha256(b).hexdigest()
def load_fixture(path, faces, fixture_dir, old_stream, manifest_sha):
    if path.exists():
        assert H(path.read_bytes())==SOURCE_SHA
        with np.load(path,allow_pickle=False) as z:
            assert np.array_equal(z['axes'],np.linspace(65,66,17))
            np.testing.assert_array_equal(faces,z['sourceFaces'])
            material=np.ascontiguousarray(z['nodes'],dtype='<f8')
    else:
        path=fixture_dir/'manifest.json'
        assert H(path.read_bytes())==manifest_sha
        m=json.loads(path.read_text())
        assert m['npzSha256']==SOURCE_SHA and tuple(m['shape'])==(17,23187,3)
        assert m['facesSha256']==H(np.ascontiguousarray(faces,dtype='<u4').tobytes())
        assert m['axes']==np.linspace(65,66,17).tolist() and len(m['parts'])==13
        payload=[]
        for i,x in enumerate(m['parts']):
            assert x['name']==f'cage-23-65-66-{i:02}.part'
            b=(fixture_dir/x['name']).read_bytes()
            assert len(b)==x['bytes'] and H(b)==x['sha256']
            payload.append(b)
        packed=b''.join(payload)
        assert H(packed)==m['partStreamSha256']
        raw=lzma.decompress(packed)
        assert H(raw)==m['xorStreamSha256']
        delta=np.frombuffer(raw,dtype='<u8').reshape(16,23187,3)
        assert H(old_stream.read_bytes())==OLD_STREAM
        base=None; n=23187*3*8
        with gzip.open(old_stream,'rb') as r:
            for _ in range(4):
                enc=r.read(n);assert len(enc)==n
                b=np.frombuffer(enc,dtype='<u8').reshape(23187,3)
                base=b if base is None else np.bitwise_xor(base,b)
            assert not r.read(1)
        assert H(base.tobytes())==P66
        cages=np.empty((17,23187,3),dtype='<u8')
        cages[-1]=base
        for i,dr in enumerate(delta):
            cages[-i-2]=np.bitwise_xor(cages[-i-1],dr)
        assert [H(x.tobytes()) for x in cages]==m['shapeSha256']
        material=cages.view('<f8')
    assert material.shape==(17,23187,3) and np.isfinite(material).all()
    assert H(material[0].tobytes())==P65 and H(material[-1].tobytes())==P66
    return material
