"""Use exact dyadic H3 prolongation except changed free nodes. No boundary
rounding, no prior failed geometry or fixed attachment changes."""
from pathlib import Path
import json,numpy as np,hashlib,sys
G=Path('../grid1100');base='posterior-proximal-h3-base1030';tag=sys.argv[1];H=lambda b:hashlib.sha256(b).hexdigest()
z=np.load(G/(tag+'.npz'));ref=np.load(G/(base+'.npz'));r=json.load(open(G/(tag+'.json')));b=(G/(base+'-hybrid1600-integers.json')).read_bytes();q=json.loads(b);assert H(b)==r['integerFieldSHA'];assert np.array_equal(z['base'],ref['field'])
same=np.flatnonzero(np.all(z['field']==ref['field'],axis=1));change=np.flatnonzero(np.any(z['field']!=ref['field'],axis=1));assert np.isin(change,ref['free']).all() and not np.isin(change,ref['fixed']).any()
rat=[float(x).as_integer_ratio()for x in z['field'][change].ravel()];den=max(q['den'],max([d for _,d in rat]or[1]));I=np.array(q['I'],dtype=object)*(den//q['den'])
for i,c in enumerate(change):I[c]=[v*(den//d)for v,d in rat[3*i:3*i+3]]
rounded=np.array([[int(v)/den for v in row]for row in I]);assert np.array_equal(rounded,z['field']);assert np.array_equal(I[same],np.array(q['I'],dtype=object)[same]*(den//q['den']))
p=G/(tag+'-hybrid1600-integers.json');p.write_text(json.dumps(dict(den=den,I=I.tolist()),separators=(',',':')));np.savez_compressed(G/(tag+'-hybrid1600-meta.npz'),lo=z['lo'],n=z['n'],step=z['step'],field=rounded,referenceRotation=z['referenceRotation'])
r.update(integerFieldSHA=H(p.read_bytes()),originalIntegerFieldSHA=H(b),changedNodes=len(change),unchangedNodes=len(same),allBoundaryExactNested=True);(G/(tag+'.json')).write_text(json.dumps(r,indent=2));print(r)
