"""Exact posterior deltoid raw source partition decoded in measured rig,
same original humeral owner points and unchanged source parent coverage."""
from pathlib import Path
import sys
a=int(sys.argv.pop(1));h=int(sys.argv.pop(1))
s=Path('research/20261231-1430/evaluate-middle1430.py').read_text().replace("P=D/'middle-canonical1430'","P=D/'deltpost-canonical1900'").replace("N0=D/'neighbor-raw1430'","N0=Path('../grid1500/deltoid-raw')").replace("middle-canonical-partition-h16-p000",f"deltpost-canonical-partition-h{h}-p000").replace("middle-canonical-partition1430","deltpost-canonical-partition1900").replace('v59TrapMiddle','v60DeltPost').replace("if x['angle']==60)","if x['angle']=="+str(a)+")").replace("['meta']['bones']['scapula']","['meta']['bones']['humerus']").replace("f'middle-{name}.bin'","f'deltpost-{name}.bin'").replace("'rawScapularPins'","'rawHumeralPins'")
exec(compile(s,'evaluate-deltpost','exec'))
