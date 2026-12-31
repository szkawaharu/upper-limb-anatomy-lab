"""Same conservative local H6 solver; BVH input clipped to *only*
triangles with nonzero movable local support, preserving their full
coordinates and original parent indices. Disjoint neighbor AABBs
conservatively skipped with trust-region bound. Exact post-audit
is unchanged; no threshold relaxation."""
from pathlib import Path
s=Path('research/20261231-1800/optimize-upper132-h6-1800.py').read_text()
s=s.replace("tag=seed+'-bonecontact1800'","tag=seed+'-fast1800'")
s=s.replace("def near_constraints(U,trust,inequality):","FAidx=np.flatnonzero(af);FAfile=G/(tag+'-active-faces.u32');F[FAidx].astype('<u4').tofile(FAfile)\nAV=np.unique(F[FAidx]);\ndef near_constraints(U,trust,inequality):")
s=s.replace("for k,bpath,fpath,bb,bf,K,_ in NB:\n  out=json.loads", "for k,bpath,fpath,bb,bf,K,_ in NB:\n  A=P[AV];pad=trust+1e-6\n  if np.any(A.max(0)+pad<bb.min(0))or np.any(bb.max(0)+pad<A.min(0)):continue\n  out=json.loads")
s=s.replace("str(Ppath/'trap-faces.bin')","str(FAfile)").replace("assert len(pairs)==out['exactCandidates']\n  key=", "assert len(pairs)==out['exactCandidates'];pairs[:,0]=FAidx[pairs[:,0]]\n  key=")
assert "FAidx[pairs[:,0]]" in s
exec(compile(s,'optimize-upper132-h6-fast','exec'))
