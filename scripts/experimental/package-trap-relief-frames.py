"""Make a lossless non-deployed fixture from the pinned relief archives."""
from pathlib import Path
import hashlib, json
import numpy as np
r=Path('test-results')
sha=lambda b:hashlib.sha256(b).hexdigest()
read=lambda p:json.loads(p.read_text())
def study(folder):
    root=r/folder
    meta=read(root/'wide-study.json')
    file=root/meta['file']
    assert sha(file.read_bytes())==meta['sha256']
    return np.load(file,allow_pickle=False),meta
def proof(folder,filename,meta,count,expected):
    q=read(r/folder/filename)
    assert q['allAssignedIntervalsPassed'] and q['direction']=='outbound'
    assert q['shapesSha256']==meta['sha256'] and len(q['rows'])==count
    assert [x['indices'] for x in q['rows']]==[[i,i+1] for i in range(count)]
    print('PACKED_RELIEF_PROOF '+json.dumps(dict(range=expected,sha=meta['sha256'],intervals=count)),flush=True)
prefix,pdata=study('prefix')
target,tdata=study('targeted')
ring,rdata=study('ring')
assert pdata['sha256']=='62549418835a2f26129ebe31ecc5e35e452a5ef14e223fa748ab421d8ea469e2'
assert np.array_equal(prefix['angles'],target['angles'][:15])
assert np.array_equal(target['angles'],ring['angles'][:16])
assert np.array_equal(prefix['nodes'],target['nodes'][:15])
assert np.array_equal(target['nodes'],ring['nodes'][:16])
assert prefix['angles'][-1]==50.5 and target['angles'][-1]==50.75 and ring['angles'][-1]==52.75
assert ring['angles'][15:].tolist()==[50.75+j/4 for j in range(9)]
proof('target-proof','swept-505-to-5075-targeted-relief.json',tdata,1,[50.5,50.75])
proof('ring-proof','swept-5075-to-5275-ring-relief.json',rdata,8,[50.75,52.75])
f=ring['faces']
assert f.shape==(46402,3) and f.min()>=0 and f.max()==23186
assert np.array_equal(f,prefix['faces']) and np.array_equal(f,target['faces'])
P=np.ascontiguousarray(ring['nodes'][:,:23187],dtype='<f4')
assert P.shape==(24,23187,3) and np.isfinite(P).all()
out=r/'relief-pack';out.mkdir(exist_ok=True)
B=P.tobytes()
I=np.ascontiguousarray(f,dtype='<u2').tobytes()
(out/'positions.f32le').write_bytes(B)
(out/'faces.u16le').write_bytes(I)
probe=[]
for frac in (.25,.5,.75):
    for k in (0,7,14,15,22):
        midpoint=P[k].astype(float)+frac*(P[k+1].astype(float)-P[k].astype(float))
        probe.append(dict(angle=float(ring['angles'][k]+frac*(ring['angles'][k+1]-ring['angles'][k])),
                          sha256=sha(np.ascontiguousarray(midpoint,dtype='<f8').tobytes())))
manifest=dict(vertices=23187,angles=ring['angles'].tolist(),faces=46402,
    dataSha256=sha(B),indexSha256=sha(I),knotHashes=[sha(k.tobytes()) for k in P],
    probeHashes=probe,provenance=[pdata['sha256'],tdata['sha256'],rdata['sha256']],releaseEligible=False)
(out/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')
print('PACKED_RELIEF_OUTPUT '+json.dumps(dict(bytes=len(B)+len(I),knots=len(P),
      sourceSha256=rdata['sha256'],releaseEligible=False)),flush=True)
