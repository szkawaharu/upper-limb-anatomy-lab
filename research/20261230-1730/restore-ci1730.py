from pathlib import Path
import numpy as np,json,hashlib,io
P=Path('/tmp/native-lat-field0200');R=Path('work0700/repo/research/20261230-1730');D=Path('work1730render');H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'))
def rd(k):
 q=m['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
X=rd('sourceFloat32');pins=rd('sourceIndex')[rd('pins')];r=json.load(open(R/'ci-fields1730.json'));assert H(X.tobytes())==r['sourceSHA'] and H(pins.tobytes())==r['pinsSHA'];parts=[]
for q in r['parts']:
 b=(R/q['file']).read_bytes();assert H(b)==q['sha256'];parts.append(b)
b=b''.join(parts);assert H(b)==r['archiveSHA'];z=np.load(io.BytesIO(b))
for row in r['rows']:
 m,k,key=row['mode'],row['block'],row['key'];W=z[key+'_mapped'];assert H(W.tobytes())==row['mappedSHA'];o={'mapped':W,'origin':z[key+'_origin'],'step':z[key+'_step'],'sourceShape':z[key+'_shape']}
 if k=='main':
  ref=z[key+'_owners'];assert H(ref.tobytes())==row['ownerReferenceSHA'];p=np.full(X.shape,np.nan,dtype='<f4');p[pins]=ref;o['position']=p
 np.savez_compressed(D/f'field-{m}-0.625-{k}.npz',**o)
