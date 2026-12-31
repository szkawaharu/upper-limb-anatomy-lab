"""Independent all82 actual 90-degree source-index point depth audit for
exact-certified shared-map samples. Bone witness ledger permits localized
diagnosis; point-only not triangle or full release acceptance."""
from pathlib import Path
import sys,json,hashlib,numpy as np
O=Path('../grid1200');H=lambda b:hashlib.sha256(b).hexdigest()
names=sys.argv[1:];assert names
for label in names:
 p=O/(label+'.json');q=json.load(open(p));f=O/(label+'.npz');a=np.load(f);m=json.load(open(O/(label+'-exact-material.json')));n=json.load(open(O/(label+'-exact-monotone.json')));assert m['allPassed']and n['allPassed']and m['fieldSHA']==n['fieldSHA']==q['fieldSHA']
 b=a['position'].astype('<f4').tobytes();assert H(b)==q['positionSHA'];(O/(label+'.f32')).write_bytes(b);(O/(label+'-combined.json')).write_text(json.dumps({'mode':q['mode'],'combinedSHA':H(b)}))
base=Path('research/20261231-1030/audit-bone-delta1030.py').read_text().replace("D/'coupled1030'/(name+'.json')","Path('../grid1200')/(name+'-combined.json')").replace("D/'coupled1030'/(name+'.f32')","Path('../grid1200')/(name+'.f32')").replace("D/'coupled1030'/('bone-delta-'+","Path('../grid1200')/('bone-delta-'+")
# Persist only sparse adverse source-index/bone witnesses, not the entire
# original atlas or duplicate raw source.
idx=base.index("src=src.replace(\"Path('research/20261231-1000/contact-bone-delta1000.json')\",")
insert="""src=src.replace("rows=[]\\nfor k,fn", "rows=[];ledger=[];grp=np.where(labels==9,0,labels);own=np.full(len(X),-1,int);own[ids]=rd('owners');\\nfor k,fn")
src=src.replace("if not (old|new).any():continue","if not (old|new).any():continue\\n  pin=(own>=0)&((own!=1)if 'slide' in m else True);\\n  for ix in np.flatnonzero(new):ledger.append({'mode':m,'bone':k,'idx':int(ix),'group':int(grp[ix]),'owner':int(own[ix]),'truePin':bool(pin[ix]),'newlyAdverse':bool(add[ix]),'depthMm':float(after[ix]),'oldDepthMm':float(before[ix])})")
src=src.replace("print(q['summary'])","print(q['summary']);import gzip;Path('../grid1200/common-bone-ledger.json.gz').write_bytes(gzip.compress(json.dumps(ledger,separators=(',',':')).encode(),mtime=0))")
"""
base=base[:idx]+insert+base[idx:]
exec(compile(base,'independent-common-source-bone','exec'))
