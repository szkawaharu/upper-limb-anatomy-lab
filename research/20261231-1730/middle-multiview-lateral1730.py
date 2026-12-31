"""Same source rays and all guards as multiview1730, but penalize
lateral screen-ray miss and insufficient forward depth, not exact depth
at transported target. Separate research comparison; no new geometry
or owner assumptions and no threshold changes."""
from pathlib import Path
p=Path('research/20261231-1730/middle-multiview-guard1730.py').read_text()
p=p.replace("tag=seed+'-multiview1730'","tag=seed+'-multiviewlateral1730'")
p=p.replace("mvWeights=np.array([250.", "mvBone=np.asarray([r['bonePointMm']for r in mvt]);mvCam=np.asarray([r['cameraDirection']for r in mvt]);mvFloor=np.minimum(.02,np.asarray([r['sourceFirstMm']for r in mvt]));assert np.max(np.abs(np.linalg.norm(mvCam,axis=1)-1))<1e-10\nmvWeights=np.array([250.")
p=p.replace("v=np.einsum('ij,ijk->ik',mvW,Y[mvJ]);d=v-mvT;loss=float(np.sum(mvWeights[:,None]*d*d))\n if grad:return loss,scatter(mvJ,mvW,2*mvWeights[:,None]*d)","v=np.einsum('ij,ijk->ik',mvW,Y[mvJ]);d=v-mvT;long=np.einsum('ij,ij->i',d,mvCam);lat=d-long[:,None]*mvCam;depth=np.einsum('ij,ij->i',v-mvBone,mvCam);miss=np.maximum(mvFloor-depth,0);loss=float(np.sum(mvWeights*(np.sum(lat*lat,axis=1)+miss*miss)))\n if grad:return loss,scatter(mvJ,mvW,2*mvWeights[:,None]*(lat-miss[:,None]*mvCam))")
assert 'mvFloor-depth' in p
exec(compile(p,'middle-multiview-lateral','exec'))
