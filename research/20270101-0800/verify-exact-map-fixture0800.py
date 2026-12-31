"""Independent exact Python nearest-even source and split map
verification on identity and nontrivial affine fixtures."""
from pathlib import Path
import numpy as np,json,sys,hashlib
from fractions import Fraction as Q
H=lambda b:hashlib.sha256(b).hexdigest();D=Path(sys.argv[1]);G=Path('../grid0700');S=Q(111,20000)
X=np.fromfile(D/'original/sourceFloat32.bin','<f4').reshape(-1,3);Z=[tuple(Q(x)for x in line.split())for line in (G/'cut-h3-fixture0800-coords.txt').read_text().splitlines()];n=len(X)+len(Z)
rows=[];I=np.unique(np.r_[np.linspace(0,len(X)-1,1000).astype(int),np.arange(len(X),n)])
for name,mat,trans in [('map-h3-fixture0800',[[1,0,0],[0,1,0],[0,0,1]],[0,0,0]),('map-affine-fixture0800',[[1.125,.0625,0],[0,.875,.03125],[-.125,0,1]],[-3.25,2.5,.125])]:
 p=G/name;src=np.fromfile(str(p)+'-source-mm.bin','<f8').reshape(-1,3);hi=np.fromfile(str(p)+'-hi.bin','<f4').reshape(-1,3);low=np.fromfile(str(p)+'-lo.bin','<f4').reshape(-1,3);dec=np.fromfile(str(p)+'-decoded.bin','<f8').reshape(-1,3);assert len(src)==len(hi)==len(low)==len(dec)==n and np.array_equal(hi.astype(float)+low.astype(float),dec)
 for i in I:
  v=tuple(Q(float(x))/S for x in X[i])if i<len(X)else Z[i-len(X)];a=np.array([float(x)for x in v]);b=np.array([float((sum(Q(float(x))*y for x,y in zip(row,v))+Q(float(t)))*S)for row,t in zip(mat,trans)]);h=b.astype('<f4');l=(b-h.astype(float)).astype('<f4');assert np.array_equal(src[i],a)and np.array_equal(hi[i],h)and np.array_equal(low[i],l)
 rows.append(dict(name=name,exactIndependentSamples=len(I),allBitExact=True,sourceSHA=H(src.tobytes()),highSHA=H(hi.tobytes()),lowSHA=H(low.tobytes())))
q=dict(scope=__doc__,rows=rows,allPassed=True);Path('research/20270101-0800/exact-map-fixture0800.json').write_text(json.dumps(q,indent=2));print(q)
