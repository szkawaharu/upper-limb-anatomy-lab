"""Exact strong monotonicity for explicit nested rational dyadic field."""
from pathlib import Path
import sys
tag=sys.argv[1]if len(sys.argv)>1 else 'middle-a105-h4-nulllocal1530';G=Path('../grid0100');name=tag+'-hybrid1600';sys.argv=[sys.argv[0],str(G/(name+'-meta.npz'))]
s=Path('research/20261231-1200/exact-common-monotone1200.py').read_text()
s=s.replace("a,d=ints(Y);rr,rden=ints(R)","qI=json.load(open(P.with_name(P.stem.replace('-meta','')+'-integers.json')));d=qI['den'];a=[int(v)for row in qI['I']for v in row];rr,rden=ints(R)").replace("'fieldSHA':H(Y.tobytes())","'integerFieldSHA':H(P.with_name(P.stem.replace('-meta','')+'-integers.json').read_bytes()),'roundedFieldSHA':H(Y.tobytes())")
exec(compile(s,'hybrid-exact-mono','exec'))
