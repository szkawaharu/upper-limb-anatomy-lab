from pathlib import Path
import numpy as np,json,hashlib,io
P=Path('/tmp/native-lat-field0200');R=Path('work0700/repo/research/20261230-1630');D=Path('work1630');H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(P/'manifest.json'))
def rd(k):
 q=m['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
X=rd('sourceFloat32');pins=rd('sourceIndex')[rd('pins')];r=json.load(open(R/'ci-fields1630.json'));assert H(X.tobytes())==r['sourceSHA']and H(pins.tobytes())==r['pinsSHA'];bs=[]
for q in r['parts']:
 b=(R/q['file']).read_bytes();assert H(b)==q['sha256'];bs.append(b)
b=b''.join(bs);assert H(b)==r['archiveSHA'];z=np.load(io.BytesIO(b))
for row in r['rows']:
 a,m,block,k=row['angle'],row['mode'],row['block'],row['key'];w=z[k+'_mapped'];assert H(w.tobytes())==row['mappedSHA'];o={'mapped':w,'origin':z[k+'_origin'],'step':z[k+'_step'],'sourceShape':z[k+'_shape']}
 if block=='main':
  v=z[k+'_owners'];assert H(v.tobytes())==row['ownerReferenceSHA'];ref=np.full(X.shape,np.nan,dtype='<f4');ref[pins]=v;o['position']=ref
 np.savez_compressed(D/f'field-{m}-{a:g}-{block}.npz',**o)
# Partition only reads the local grid geometry extent/phase. Exact
# selected local field has the same source extent as the prior guard.
import shutil
shutil.copy2(D/'field-fixed-0.5-local.npz','work1600/coarse-expanded-guard-fixed-1.npz')
