"""Restore exact VTK-sampled source proximity diagnostic input, without
duplicating both full and retained subsets. No original atlas changes."""
from pathlib import Path
import json,hashlib,sys,numpy as np
P=Path('research/20261231-1130');D=Path('../grid1130');D.mkdir(exist_ok=True)
H=lambda x:hashlib.sha256(x).hexdigest()
orig=D/'source-coupling1130.npz';ret=D/'source-coupling-retained1130.npz'
if sys.argv[1]=='pack':
 with np.load(orig) as f:a={k:f[k]for k in f.files}
 with np.load(ret) as f:b={k:f[k]for k in f.files}
 # Repeated exact rows possible; use ordered subsequence, preserving identity.
 j=0;I=[]
 for g,x,y in zip(b['groups'],b['a'],b['b']):
  while not(np.array_equal(g,a['groups'][j])and np.array_equal(x,a['a'][j])and np.array_equal(y,a['b'][j])):j+=1
  I.append(j);j+=1
 I=np.asarray(I,dtype=np.int64);assert all(np.array_equal(a[k][I],b[k])for k in a)
 raw=orig.read_bytes();parts=[]
 for j in range(0,len(raw),64000):
  p=P/f'source-proximity1130.part{j//64000:02d}';q=raw[j:j+64000];p.write_bytes(q);parts.append({'path':p.name,'bytes':len(q),'sha256':H(q)})
 meta={'scope':__doc__,'originalSHA':H(raw),'retainedSHA':H(ret.read_bytes()),'originalBytes':len(raw),'retainedBytes':ret.stat().st_size,'retainedIndices':I.tolist(),'parts':parts}
 (P/'source-proximity1130.json').write_text(json.dumps(meta,separators=(',',':')));print('parts',len(parts),'retained',len(I))
else:
 meta=json.load(open(P/'source-proximity1130.json'));raw=b''
 for p in meta['parts']:
  q=(P/p['path']).read_bytes();assert len(q)==p['bytes'] and H(q)==p['sha256'];raw+=q
 assert H(raw)==meta['originalSHA'];orig.write_bytes(raw)
 a=np.load(orig);I=np.asarray(meta['retainedIndices'],np.int64);np.savez_compressed(ret,**{k:a[k][I]for k in a.files});assert H(ret.read_bytes())==meta['retainedSHA']
 print('exact original / retained source proximity restored')
