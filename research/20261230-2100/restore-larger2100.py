from pathlib import Path
import json,hashlib,zstandard as zstd,numpy as np,sys
R=Path(sys.argv[1]);D=Path(sys.argv[2]);P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();M=json.load(open(P/'manifest.json'));r=json.load(open(R/'larger-diagnostic-fields2100.json'))
def rd(k):
 q=M['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
pins=rd('sourceIndex')[rd('pins')];X=rd('sourceFloat32');assert H(X.tobytes())==r['sourceSHA'] and H(pins.tobytes())==r['pinsSHA'];parts=[]
for q in r['parts']:
 b=(R/q['file']).read_bytes();assert H(b)==q['sha256'];parts.append(b)
z=b''.join(parts);assert H(z)==r['archiveSHA'];b=zstd.ZstdDecompressor().decompress(z);assert H(b)==r['rawSHA'];off=0;last={}
for row in r['rows']:
 key=tuple(row['xorKey']);n=row['bytes'];v=np.frombuffer(b[off:off+n],'<u8').copy();off+=n
 if row['xorPrevious']:v^=last[key]
 assert H(v.tobytes())==row['sha256'];last[key]=v.copy();g={row['key']:v.view('<f8').reshape(*row['shape'],3),'origin':np.array(row['origin']),'step':row['step'],'sourceShape':np.array(row['shape'])}
 if row['block']=='main':
  k=tuple(row['ownerXorKey']);n=row['ownerBytes'];v=np.frombuffer(b[off:off+n],'<u4').copy();off+=n
  if row['ownerXorPrevious']:v^=last[k]
  assert H(v.tobytes())==row['ownerSHA'];last[k]=v.copy();ref=np.full(X.shape,np.nan,dtype='<f4');ref[pins]=v.view('<f4').reshape(-1,3);g['position']=ref
 f=D/row['path'];f.parent.mkdir(exist_ok=True,parents=True);np.savez_compressed(f,**g)
assert off==len(b);print('Verified and restored',len(r['rows']),'exact field arrays')
