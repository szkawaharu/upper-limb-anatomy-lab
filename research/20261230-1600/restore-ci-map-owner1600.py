from pathlib import Path
import json,hashlib,numpy as np,io
P=Path('/tmp/native-lat-field0200');R=Path('work0700/repo/research/20261230-1600');H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'))
def rd(k):
 r=m['files'][k];b=(P/r['file']).read_bytes();assert H(b)==r['sha256'];return np.frombuffer(b,r['dtype']).reshape(r['shape'])
X=rd('sourceFloat32');pins=rd('sourceIndex')[rd('pins')];r=json.load(open(R/'ci-map-owner1600.json'));assert H(X.tobytes())==r['sourceSHA'] and H(pins.tobytes())==r['pinsSHA'];bs=[]
for q in r['parts']:
 b=(R/q['file']).read_bytes();assert H(b)==q['sha256'];bs.append(b)
b=b''.join(bs);assert H(b)==r['archiveSHA'];z=np.load(io.BytesIO(b))
for row in r['rows']:
 k=row['key'];W=z[k+'_mapped'];v=z[k+'_owners'];assert H(W.tobytes())==row['mappedSHA']and H(v.tobytes())==row['ownerReferenceSHA']
 # Only owner identity is used by eval. NaN elsewhere explicitly
 # prevents this from being mistaken for full original position.
 ref=np.full(X.shape,np.nan,dtype='<f4');ref[pins]=v
 p=Path(row['path']);np.savez_compressed(p,origin=z[k+'_origin'],step=z[k+'_step'],sourceShape=z[k+'_shape'],mapped=W,position=ref,sourceSHA=H(X.tobytes()))
