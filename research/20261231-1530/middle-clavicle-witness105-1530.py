"""Actual raw versus strong chart support and free support of middle
clavicle contacts at 105. No model ownership changes."""
from pathlib import Path
from types import SimpleNamespace
s=Path('research/20261231-1430/middle-clavicle-witness1430.py').read_text().replace("if x['angle']==60)","if x['angle']==105)").replace("clavicle-witness1430.json","clavicle-witness105-1530.json")
s=s.replace("t=load('t','research/20261231-1400/trap-grid-screen1400.py');nd=load('nd','research/20261231-1330/native-depth1330.py');g=t.g;D=t.D;S=t.S;H=t.H","D=Path('../grid1400');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest();nd=load('nd','research/20261231-1330/native-depth1330.py')\nq=Path('research/20261231-1000/component-grid1000.py').read_text();exec(q[q.index('def weights('):q.index('def locks(')]);g=SimpleNamespace(weights=weights)\n")
# remove semicolon after inserted newline to preserve statement
s=s.replace("\n;P=D/","\nP=D/")
exec(compile(s,'middle105-clavicle-witness','exec'))
