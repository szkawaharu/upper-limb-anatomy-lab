from pathlib import Path
import sys,json,hashlib,numpy as np,zstandard as zstd
D=Path('work1800bridge/pack/restored');D.mkdir(exist_ok=True,parents=True);R=Path(sys.argv[1])if len(sys.argv)>1 else Path('work1730');P=Path('/tmp/native-lat-field0200');H=lambda b:hashlib.sha256(b).hexdigest();r=json.load(open(R/'selected-bridge1800.json'));m=json.load(open(P/'manifest.json'))
def rd(k):
 q=m['files'][k];b=(P/q['file']).read_bytes();assert H(b)==q['sha256'];return np.frombuffer(b,q['dtype']).reshape(q['shape'])
pins=rd('sourceIndex')[rd('pins')];X=rd('sourceFloat32');assert H(pins.tobytes())==r['pinsSHA'] and H(X.tobytes())==r['sourceSHA'];parts=[]
for q in r['parts']:
 b=(R/q['file']).read_bytes();assert H(b)==q['sha256'];parts.append(b)
z=b''.join(parts);assert H(z)==r['archiveSHA'];b=zstd.ZstdDecompressor().decompress(z);assert H(b)==r['rawSHA'];off=0;last={}
for row in r['rows']:
 key=row['mode'],row['block'];n=row['bytes'];v=np.frombuffer(b[off:off+n],'<u8').copy();off+=n
 if row['xorPrevious']:v^=last[key]
 assert H(v.tobytes())==row['sha256'];last[key]=v.copy();w=v.view('<f8').reshape(*row['shape'],3);g={row['key']:w,'origin':np.array(row['origin']),'step':row['step'],'sourceShape':np.array(row['shape'])}
 if row['block']=='main':
  k=row['mode'],'owners';n=row['ownerBytes'];v=np.frombuffer(b[off:off+n],'<u4').copy();off+=n
  if row['ownerXorPrevious']:v^=last[k]
  assert H(v.tobytes())==row['ownerSHA'];last[k]=v.copy();ref=np.full(X.shape,np.nan,dtype='<f4');ref[pins]=v.view('<f4').reshape(-1,3);g['position']=ref
 f=D/row['file']
 if f.exists():
  old=np.load(f);assert H(old[row['key']].tobytes())==row['sha256'];assert 'position'not in g or H(old['position'][pins].tobytes())==row['ownerSHA']
 else:np.savez_compressed(f,**g)
assert off==len(b);print('all',len(r['rows']),'selected exact fields restored and verified')
