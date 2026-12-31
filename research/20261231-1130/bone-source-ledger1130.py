"""All 82 original bone point depths for oriented fixed/guarded source arrays,
sparse exact source-index witness ledger, grouped by source material group
and true pin owner. Numerical signed depth only; no triangle clearance."""
from pathlib import Path
import sys,hashlib,json,numpy as np
D=Path('../grid1100');O=Path('../grid1130');H=lambda b:hashlib.sha256(b).hexdigest()
labels=sys.argv[1:];assert len(labels)==2
audit=Path('research/20261231-1100/audit-full-combined1100.py').read_text()
# Reuse same independent bone implementation and exact original source arrays.
base=Path('research/20261231-1030/audit-bone-delta1030.py').read_text()
base=base.replace("D/'coupled1030'/(name+'.json')","Path('../grid1100')/(name+'-combined.json')").replace("D/'coupled1030'/(name+'.f32')","Path('../grid1100')/(name+'.f32')").replace("D/'coupled1030'/('bone-delta-'+","Path('../grid1130')/('bone-ledger-base-'+")
# Inject a sparse source-index ledger, only new/retained adverse pairs.
old="src=src.replace(\"Path('research/20261231-1000/contact-bone-delta1000.json')\","
idx=base.index(old)
insert="""src=src.replace("rows=[]\\nfor k,fn", "rows=[];ledger=[];grp=np.where(labels==9,0,labels);own=np.full(len(X),-1,int);own[ids]=rd('owners');\\nfor k,fn")
src=src.replace("if not (old|new).any():continue","if not (old|new).any():continue\\n  pin=(own>=0)&((own!=1)if 'slide' in m else True);\\n  for ix in np.flatnonzero(new):ledger.append({'mode':m,'bone':k,'idx':int(ix),'group':int(grp[ix]),'owner':int(own[ix]),'truePin':bool(pin[ix]),'newlyAdverse':bool(add[ix]),'depthMm':float(after[ix]),'oldDepthMm':float(before[ix])})")
src=src.replace("print(q['summary'])","print(q['summary']);import gzip;Path('../grid1130/bone-source-ledger1130.json.gz').write_bytes(gzip.compress(json.dumps(ledger,separators=(',',':')).encode(),mtime=0))")
"""
base=base[:idx]+insert+base[idx:]
exec(compile(base,'independent-source-bone-ledger','exec'))
