"""CPU front-layer comparison of source-preserving 105 rayfit and
middle guard, separate and together. Actual WebKit gate remains."""
from pathlib import Path
s=Path('research/20261231-1530/middle-cpu-sweep1530.py').read_text()
a=s.index("for mode in ['0','0.25','1','3']:");b=s.index("for i,(mode,d)",a)
s=s[:a]+"""
v=decoded('trap-intermediate-105-1500-rayfit1530','trap')
m=decoded('middle-separate-a105-h16-1530-ray1-boneguard1530','middle')
q=base.copy();q[ui]=v;all_cases.append(('upper-rayfit',q))
q=base.copy();q[mi]=m;all_cases.append(('upper+middle-guard',q))
q=base.copy();q[mi]=m;q[ui]=v;all_cases.append(('both-guard',q))
"""+s[b:]
s=s.replace('middle-cpu-sweep1530','guard-cpu-sweep1530')
exec(compile(s,'guard-sweep','exec'))
