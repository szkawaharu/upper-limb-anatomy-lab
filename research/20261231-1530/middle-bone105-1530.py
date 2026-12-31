"""Independent source-relative 82 bone diagnostic for middle chart
105 candidates and same original-stock raw lift estimate."""
from pathlib import Path
p=Path('research/20261231-1430/middle-bone1430.py').read_text()
# Replace top dependency on LAT and historical high chart, extracting only weights.
p=p.replace("a=60;k='v59TrapMiddle'","a=105;k='v59TrapMiddle'").replace("tag='middle-60-1430'","tag='middle-105-1530'").replace("middle-bone60-1430.json","middle-bone105-1530.json")
needle="exec(compile(s,'middle-bone-depth','exec'))"
prefix="""from types import SimpleNamespace
a=s.index("t=load('t'");b=s.index("tag=sys.argv[1]",a) if "tag=sys.argv[1]" in s[a:] else s.index("a=105;k='v59TrapMiddle'",a)
s=s[:a]+'''D=Path('../grid1400');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();ts=time.time();R=Path('/tmp/stock-component1000');P=D/'neighbor-raw1430';nd=load('nd','research/20261231-1330/native-depth1330.py')
from types import SimpleNamespace
q=Path('research/20261231-1000/component-grid1000.py').read_text();exec(q[q.index('def weights('):q.index('def locks(')]);g=SimpleNamespace(weights=weights)
'''+s[b:]
"""
exec(compile(p.replace(needle,prefix+needle),'middle-bone105-wrapper','exec'))
