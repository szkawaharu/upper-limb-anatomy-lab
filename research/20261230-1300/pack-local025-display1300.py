"""Sparse bitwise .25-degree combined two-block actual candidate
relative to neutral source-contact-conforming runtime. No duplicate
source atlas, exact local partition and maps separately retained."""
from pathlib import Path
import numpy as np,json,hashlib,io
D=Path('work1300/results');B=Path('work1300/final');C=Path('work1300/local025');H=lambda b:hashlib.sha256(b).hexdigest()
p=np.load(B/'compact-common-partition1200.npz');q=np.load(C/'compact-common-partition1200.npz');z=np.load(D/'local-trap-partition1300.npz');F=p['faces'];G=q['faces'];cp=z['parent'];assert np.array_equal(G,z['faces']);counts=np.bincount(cp,minlength=len(F));assert np.all(counts>=1)
ix=np.flatnonzero(counts!=1).astype('<u4');ct=counts[ix].astype('<u4');start=np.r_[0,np.cumsum(counts)];rep=np.concatenate([G[start[i]:start[i+1]]for i in ix]);assert np.array_equal(G[start[np.flatnonzero(counts==1)]],F[counts==1])
arr={'faceIndex':ix,'faceCount':ct,'replacement':rep};rows=[]
for mode in ['fixed','slide']:
 a=np.fromfile(B/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3);b=np.fromfile(C/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3);u=a.view('<u4');v=b[:len(a)].view('<u4');ix=np.flatnonzero(np.any(u!=v,axis=1)).astype('<u4');xo=u[ix]^v[ix];t=u.copy();t[ix]^=xo;assert np.array_equal(t,v);arr[mode+'_index']=ix;arr[mode+'_xor']=xo;arr[mode+'_append']=b[len(a):];rows.append({'mode':mode,'referenceSHA':H(a.tobytes()),'positionSHA':H(b.tobytes()),'changedOriginalCompactVertices':len(ix),'newVertices':len(b)-len(a)})
o=io.BytesIO();np.savez_compressed(o,**arr);b=o.getvalue();parts=[]
for i,j in enumerate(range(0,len(b),295000)):
 f=D/f'local025-display-recovery1300.part{i:02d}';f.write_bytes(b[j:j+295000]);parts.append({'file':f.name,'bytes':f.stat().st_size,'sha256':H(f.read_bytes())})
r={'scope':__doc__,'archiveSHA':H(b),'bytes':len(b),'parts':parts,'referenceFacesSHA':H(F.tobytes()),'facesSHA':H(G.tobytes()),'referenceFaces':len(F),'faces':len(G),'replacedFaces':int((counts!=1).sum()),'referenceVertices':len(a),'vertices':len(np.fromfile(C/'compact-common-fixed1200.f32','<f4'))//3,'rows':rows,'releaseReady':False}
(D/'local025-display-recovery1300.json').write_text(json.dumps(r,indent=2));print(r)
