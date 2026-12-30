"""Exact compact runtime buffers, not the regenerable rational partition
or duplicate original mesh. Original common raw vertex rows stay in the
previous exact grid archive. Preserve all draw evidence for reproduction."""
from pathlib import Path
import numpy as np,json,hashlib,zipfile,io
D=Path('work1230/phase');OUT=Path('work1230/results');H=lambda b:hashlib.sha256(b).hexdigest();q=np.load(D/'compact-common-partition1200.npz');r=json.load(open(D/'compact-common-partition1200.json'));F=q['faces'];n=r['originalVertices'];assert H(F.tobytes())==r['facesSHA']
vf=np.fromfile(D/'compact-common-fixed1200.f32','<f4').reshape(-1,3);vs=np.fromfile(D/'compact-common-slide1200.f32','<f4').reshape(-1,3)
patch={}
for mode,v in [('fixed',vf),('slide',vs)]:
 prior=np.load(Path('work1200/results')/f'constrained-phase-{mode}-8-0.2-300-0.49-0.171200.npz')['position'];assert np.array_equal(v[:n],prior);a0=prior.view('<u4');a1=v[:n].view('<u4');jj=np.flatnonzero(np.any(a0!=a1,axis=1)).astype('<u4');patch[mode+'OrigIndex']=jj;patch[mode+'OrigXor']=a0[jj]^a1[jj];assert np.all((a0[jj]^a1[jj])==0x80000000) or np.all(np.isin(a0[jj]^a1[jj],[0,0x80000000]));print(mode,'signed zero bit patch',len(jj))
A=vf[n:];B=vs[n:];U=A.view('<u4');V=B.view('<u4');idx=np.flatnonzero(np.any(U!=V,axis=1)).astype('<u4');xor=U[idx]^V[idx];fdel=np.diff(np.r_[np.uint32(0),F.ravel()].view('<i4')).astype('<i4');assert np.array_equal(np.cumsum(fdel,dtype=np.int64).reshape(F.shape),F)
out=io.BytesIO();np.savez_compressed(out,append=A,index=idx,xor=xor,faceDelta=fdel,**patch);b=out.getvalue()
parts=[]
for i,j in enumerate(range(0,len(b),295000)):
 p=OUT/f'phase-compact-display-recovery1230.part{i:02d}';p.write_bytes(b[j:j+295000]);parts.append({'file':p.name,'bytes':p.stat().st_size,'sha256':H(p.read_bytes())})
m={'scope':__doc__,'bytes':len(b),'archiveSHA':H(b),'parts':parts,'originalVertices':n,'vertices':len(vf),'faces':len(F),'facesSHA':H(F.tobytes()),'fixedSHA':H(vf.tobytes()),'slideSHA':H(vs.tobytes()),'releaseReady':False};(OUT/'phase-compact-display-recovery1230.json').write_text(json.dumps(m,indent=2));print(m)
