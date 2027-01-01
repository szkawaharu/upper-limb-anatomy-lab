"""Reuse exact dyadic invariant certificate with explicit nested rational
node integers instead of rounded binary64 nodes."""
from pathlib import Path
import sys
tag=sys.argv[1]if len(sys.argv)>1 else 'middle-a105-h4-nulllocal1530';G=Path('../grid1100');name=tag+'-hybrid1600';sys.argv=[sys.argv[0],str(G/(name+'-meta.npz'))]
s=Path('research/20261231-1000/exact-grid-material1000.py').read_text()
a=s.index('rat=[float');b=s.index('def sub',a)
s=s[:a]+"""qI=json.load(open(P.with_name(P.stem.replace('-meta','')+'-integers.json')));den=qI['den'];I=[tuple(int(v)*hd for v in row)for row in qI['I']];K=den*hr;K2=K*K;K3=K*K;assert len(I)==len(Y)
K3=K*K*K
"""+s[b:]
s=s.replace("'fieldSHA':H(Y.tobytes())","'integerFieldSHA':H(P.with_name(P.stem.replace('-meta','')+'-integers.json').read_bytes()),'roundedFieldSHA':H(Y.tobytes())")
exec(compile(s,'hybrid-exact-material','exec'))
