"""Exact original atlas rational affine source partition. No tiny-child
tolerance waiver; use canonical source geometry instead of transformed
binary64 coordinates. Original source face/vertex IDs retained."""
from pathlib import Path
s=Path('research/20261231-1200/partition-common-parallel1200.py').read_text()
s=s.replace("P=Path('/tmp/native-lat-field0200');M=json.load(open(P/'manifest.json'))","P=Path('../grid0830/serratus');M=json.load(open(P/'canonical-manifest.json'))").replace("../grid1200/partition-h","../grid0830/serratus-canonical-partition-h")
s=s.replace("X64=X.astype(float)/float(S)","X64=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3)")
s=s.replace("src=Path('research/20261231-1000/partition16-1000.py').read_text()","src=Path('research/20261231-1000/partition16-1000.py').read_text().replace(\"P=Path('/tmp/native-lat-field0200')\",\"P=Path('../grid0830/serratus')\").replace(\"open(P/'manifest.json')\",\"open(P/'canonical-manifest.json')\").replace(\"def src(i):return tuple(Q.from_float(float(x))/S for x in X[i])\",\"def src(i):\\n a,b,c=[Q(float(x))for x in X[i]];return (-(a+14),Q(17,10)/S+c-1341,b+72+Q(2,25)/S)\").replace(\"X64=X.astype(float)/float(S)\",\"X64=np.fromfile(P/'canonicalSourceMm.bin','<f8').reshape(-1,3)\")")
s=s.replace("stem='common-source-partition1200'","stem='serratus-canonical-partition1300'").replace("source=np.concatenate([X,new])","source=np.concatenate([np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3),new.astype('<f8')])")
assert 'Q(17,10)' in s and 'canonical-manifest' in s
exec(compile(s,'parallel-canonical-serratus','exec'))
