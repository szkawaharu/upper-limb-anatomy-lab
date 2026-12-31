"""Exact canonical source child evaluation of raw atlas source; static
vertices exact relative to canonical original affine world encoding.
No rounded tiny triangle tolerance or source omission."""
from pathlib import Path
s=Path('research/20261231-1300/evaluate-serratus1300.py').read_text()
s=s.replace("serratus-partition-h12-p000","serratus-canonical-partition-h12-p000").replace("serratus-source-partition1300","serratus-canonical-partition1300")
s=s.replace("s=s.replace(\"chosen=next","s=s.replace(\"open(P/'manifest.json')\",\"open(P/'canonical-manifest.json')\").replace(\"np.array_equal(p['source'][:n0],X0)\",\"np.array_equal(p['source'][:n0],np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3))\").replace(\"return tuple(Q.from_float(float(x))/S for x in X0[i])if i<n0 else tuple(Q(x)for x in new[i-n0])\",\"if i<n0:\\n  a,b,c=[Q(float(x))for x in X0[i]];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)\\n return tuple(Q(x)for x in new[i-n0])\")\ns=s.replace(\"chosen=next")
s=s.replace("Xhi=X0.astype('<f4');Xlo=(X0-Xhi.astype(float)).astype('<f4')","Xworld=np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3);Xhi=Xworld.astype('<f4');Xlo=(Xworld-Xhi.astype(float)).astype('<f4')")
exec(compile(s,'canonical-serratus-eval-wrapper','exec'))
