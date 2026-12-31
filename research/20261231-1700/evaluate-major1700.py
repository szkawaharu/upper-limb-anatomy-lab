"""Exact source-conforming rhomboid major evaluation at measured 105.
No literal inherited endpoint weights; original weight hash verified,
no owner reassignment or new anchors. Shape and decoded bytes audited."""
from pathlib import Path
s=Path('research/20261231-1430/evaluate-middle1430.py').read_text().replace('middle-canonical','major-canonical').replace('major-canonical-partition-h16-p000','major-canonical-partition-h4-p000').replace('v59TrapMiddle','v58RhomboidMajor').replace("if x['angle']==60)","if x['angle']==105)")
s=s.replace("mask=w[parent]==1;rig=next", "assert not np.any((w==0)|(w==1));assert H(w.tobytes())==st['files']['weights']['sha'];mask=(w[parent]==1)|(w[parent]==0);rig=next")
s=s.replace("f'middle-{name}.bin'","f'major-{name}.bin'").replace("'rawScapularPins':int(mask.sum())","'rawTrueOwnerPins':int(mask.sum()),'virtualTrueOwnerPins':int(((w==0)|(w==1)).sum()),'sourceWeightSHA':H(w.tobytes())")
exec(compile(s,'evaluate-major','exec'))
