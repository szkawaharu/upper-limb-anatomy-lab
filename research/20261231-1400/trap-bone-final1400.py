"""Whole82 independent native direction audit on previous and new
high135 material chart. Same frozen samples as source; compare new
versus both earlier historical cut and immediate chart. No full
triangle or device acceptance."""
from pathlib import Path
s=Path('research/20261231-1400/trap-bone-audit1400.py').read_text()
s=s.replace("d0,n0=depth(m,X0,lo,hi);prev=None;out={}","d0,n0=depth(m,X0,lo,hi);prev=None;immediate=None;out={}")
s=s.replace("out[k]=q","if k!='old':\n    if immediate is None:immediate=v.copy();q.update(newVsImmediate=0,worseVsImmediate=0)\n    else:q.update(newVsImmediate=int((sel&(immediate<=.1)).sum()),worseVsImmediate=int((v>np.maximum(immediate,.1)+1e-6).sum()))\n   out[k]=q")
s=s.replace("trap-bone-audit1400.json","trap-bone-final1400.json")
exec(compile(s,'trap-bone-final-audit','exec'))
