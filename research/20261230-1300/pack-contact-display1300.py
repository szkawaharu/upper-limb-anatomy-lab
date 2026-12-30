"""Sparse exact topology and Float32 position changes for contact-conforming
display, based on proven prior rounded compact mesh. No duplicate full
face/index archives or source data."""
from pathlib import Path
import numpy as np,json,hashlib,io,collections
D=Path('work1300/results');B=Path('work1230/rounded');C=Path('work1300/final');H=lambda b:hashlib.sha256(b).hexdigest()
p=np.load(B/'compact-common-partition1200.npz');q=np.load(C/'compact-common-partition1200.npz');F=p['faces'];G=q['faces'];feat=json.load(open(D/'point-feature1300.json'));edges=collections.defaultdict(set)
for r in feat['rows']:
 pt=tuple(r['pointModelExact'])
 for k,name in enumerate(['A','B']):
  f=F[r['child'][k]];j=r['featureIndex'+name];e=tuple(sorted(map(int,(f[j],f[(j+1)%3]))));edges[e].add(pt)
ids=[];counts=[];children=[];out=[];pos=0
for i,f in enumerate(F):
 k=1+sum(len(edges.get(tuple(sorted(map(int,(f[j],f[(j+1)%3])))),[]))for j in range(3))
 if k==1:assert np.array_equal(f,G[pos])
 else:ids.append(i);counts.append(k);children.extend(G[pos:pos+k].tolist())
 out.extend(G[pos:pos+k].tolist());pos+=k
assert pos==len(G) and np.array_equal(np.asarray(out,dtype='<u4'),G)
arr={'faceIndex':np.asarray(ids,dtype='<u4'),'faceCount':np.asarray(counts,dtype='<u4'),'replacement':np.asarray(children,dtype='<u4')};rows=[]
for mode in ['fixed','slide']:
 a=np.fromfile(B/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3);b=np.fromfile(C/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3);assert len(b)>len(a);u=a.view('<u4');v=b[:len(a)].view('<u4');ix=np.flatnonzero(np.any(u!=v,axis=1)).astype('<u4');xo=u[ix]^v[ix];t=u.copy();t[ix]^=xo;assert np.array_equal(t,v);arr[mode+'_index']=ix;arr[mode+'_xor']=xo;arr[mode+'_append']=b[len(a):];rows.append({'mode':mode,'referenceSHA':H(a.tobytes()),'positionSHA':H(b.tobytes()),'changedOriginalCompactVertices':len(ix),'newVertices':len(b)-len(a)})
o=io.BytesIO();np.savez_compressed(o,**arr);b=o.getvalue();(D/'contact-display-recovery1300.npz').write_bytes(b)
r={'scope':__doc__,'archive':'contact-display-recovery1300.npz','archiveSHA':H(b),'bytes':len(b),'referenceFacesSHA':H(F.tobytes()),'facesSHA':H(G.tobytes()),'referenceFaces':len(F),'faces':len(G),'replacedFaces':len(ids),'referenceVertices':len(a),'vertices':len(np.fromfile(C/'compact-common-fixed1200.f32','<f4'))//3,'rows':rows,'releaseReady':False}
(D/'contact-display-recovery1300.json').write_text(json.dumps(r,indent=2));print(r)
