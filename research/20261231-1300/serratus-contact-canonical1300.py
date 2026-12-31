"""Exact canonical source contact for raw serratus; source classification
uses exact atlas affine rationals, actual decoded geometry uses Float64.
Whole mixed and self gates distinct. No clinical or release claim."""
from pathlib import Path
s=Path('research/20261231-1300/serratus-contact1300.py').read_text().replace("S0=rd('sourceWorld','<f8',(-1,3))","S0=np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3);RAW=rd('rawAtlas','<f8',(-1,3));SX=Q(111,20000)")
s=s.replace("def e(v):return tuple(Q.from_float(float(x))for x in v)","def e(v):return tuple(Q.from_float(float(x))for x in v)\n@lru_cache(None)\ndef srce(i):\n a,b,c=[Q(float(x))for x in RAW[i]];return (-(a+14)*SX,Q(17,10)+(c-1341)*SX,(b+72)*SX+Q(2,25))")
s=s.replace("def a0(i):return e(A0[i])","def a0(i):return srce(i) if A0 is S0 else e(A0[i])").replace("def b0(i):return e(B0[i])","def b0(i):return srce(i) if B0 is S0 else e(B0[i])")
exec(compile(s,'canonical-raw-exact-contact','exec'))
