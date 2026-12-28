"""Identify inherited full-source self pairs; distinguish nonvolumetric surfaces from material faces."""
from pathlib import Path as P
import numpy as np,json,vtk
from vtk.util.numpy_support import vtk_to_numpy
D=P('recovery1229-0830')
src=P('recovery1229-0700/procedural_pair_audit0700.py').read_text();exec(compile(src[:src.index("D=P('recovery1229-0700')")],'exact pair helper','exec'))
z=np.load(D/'map/posterior-full-source.npz');V=z['positionsMm'];F=z['faces'].astype(int)
t=np.load(D/'tetra/original-boundary-tets.npz');so=set(t['surfaceOnlyFaces'].tolist());sv=set(t['surfaceOnlyIndices'].tolist())
h,u,n=enumerate_pairs(V[F],V[F],F,F,True)
def describe(pairs):
 return [{'pair':[int(i),int(j)],'surfaceOnlyFaces':[i in so,j in so],'surfaceOnlyVertices':[len(set(F[i])&sv),len(set(F[j])&sv)],'vertices':[F[i].tolist(),F[j].tolist()],'triangleAreaMm2':[float(np.linalg.norm(np.cross(V[g[1]]-V[g[0]],V[g[2]]-V[g[0]]))/2)for g in [F[i],F[j]]]}for i,j in sorted(pairs)]
r={'scope':'Full original posterior native source self-contact pair identity; explicitly retained nonvolumetric sheets.','materialSurfaceFaces':len(F)-len(so),'surfaceOnlyFaces':len(so),'restSelfIntersections':describe(h),'restUnresolved':describe(u),'aabb':n,'releaseReady':False}
(D/'source-sheet-contact.json').write_text(json.dumps(r,indent=2));print(json.dumps(r),flush=True)
