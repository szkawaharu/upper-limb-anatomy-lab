"""Necessary unchanged material area bound on every fixed triangle of
each H6 shared ambient tetrahedron; pair-length and fully-fixed tets are
not enough. Reports unavoidable constraints, never moves true source."""
from pathlib import Path
import numpy as np,json
s=Path('research/20261231-2100/preserve-h6-scan2100.py').read_text();exec(s[:s.index('X=node[fixed]')])
# Reconstruct the four vertices of each Freudenthal tetra from ordered edge path.
# ia/ib columns correspond to coordinate axes; unique vertex set from their union.
verts=np.sort(np.concatenate([ia,ib],axis=1),axis=1)
verts=verts[:,[0,1,3,5]] if False else np.array([np.unique(r)for r in verts]);assert verts.shape==(len(ia),4)
fm=np.zeros(N,bool);fm[fixed]=True;tri=verts[:,[[0,1,2],[0,1,3],[0,2,3],[1,2,3]]].reshape(-1,3)
tri=np.unique(tri[fm[tri].all(1)],axis=0);X=node[tri];Y=ownerRef[tri];norm=lambda v:np.linalg.norm(v,axis=1);sa=norm(np.cross(X[:,1]-X[:,0],X[:,2]-X[:,0]));ar=norm(np.cross(Y[:,1]-Y[:,0],Y[:,2]-Y[:,0]))/sa
bad=np.flatnonzero((ar<.5)|(ar>2));out=dict(scope=__doc__,triangles=len(tri),bad=len(bad),min=float(ar.min()),max=float(ar.max()),witness=[dict(node=tri[i].tolist(),ratio=float(ar[i]),source=node[tri[i]].tolist(),positions=ownerRef[tri[i]].tolist())for i in bad[:100]],releaseReady=False)
(G/'fixed-triangle-necessary2100.json').write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='witness'})
