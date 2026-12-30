"""Sparse actual protected and ULP-rounded display buffers relative to
the already archived phase compact geometry. Same topology, no duplicate
faces, source or common grid. Exact bitwise hashes."""
from pathlib import Path
import numpy as np,json,hashlib,io
D=Path('work1230/results');H=lambda b:hashlib.sha256(b).hexdigest();p=Path('work1230/phase');q=np.load(p/'compact-common-partition1200.npz');F=q['faces'];fsha=H(F.tobytes());rows=[];arrays={}
for mode in ['fixed','slide']:
 v=np.fromfile(p/f'compact-common-{mode}1200.f32','<f4').reshape(-1,3);u=np.fromfile(f'work1230/protected/compact-common-{mode}1200.f32','<f4').reshape(-1,3);w=np.fromfile(f'work1230/rounded/compact-common-{mode}1200.f32','<f4').reshape(-1,3)
 for label,a,b in [('protected',v,u),('rounded',u,w)]:
  a0=a.view('<u4');b0=b.view('<u4');ix=np.flatnonzero(np.any(a0!=b0,axis=1)).astype('<u4');xo=a0[ix]^b0[ix];t=a0.copy();t[ix]^=xo;assert np.array_equal(t,b0);key=label+'_'+mode;arrays[key+'_index']=ix;arrays[key+'_xor']=xo;rows.append({'mode':mode,'label':label,'referenceSHA':H(a.tobytes()),'positionSHA':H(b.tobytes()),'changedVertices':len(ix),'key':key})
out=io.BytesIO();np.savez_compressed(out,**arrays);b=out.getvalue();parts=[]
for i,j in enumerate(range(0,len(b),295000)):
 f=D/f'protected-display-recovery1230.part{i:02d}';f.write_bytes(b[j:j+295000]);parts.append({'file':f.name,'bytes':f.stat().st_size,'sha256':H(f.read_bytes())})
r={'scope':__doc__,'archiveSHA':H(b),'bytes':len(b),'parts':parts,'rows':rows,'facesSHA':fsha,'vertices':len(v),'faces':len(F),'releaseReady':False};(D/'protected-display-recovery1230.json').write_text(json.dumps(r,indent=2));print(r)
