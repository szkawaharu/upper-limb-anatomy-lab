"""Recover original compressed source witness ledgers using exact chunk hashes.
Do not reconstruct protected or anatomical source geometry, only diagnostic
guide evidence from verified same-body comparison."""
from pathlib import Path
import json,hashlib,gzip,sys
D=Path(__file__).resolve().parent;H=lambda b:hashlib.sha256(b).hexdigest();P=D/'visual-guide-archives0900.json';cmd=sys.argv[1]
files=['visible-source-witness0900.json.gz','compact-shoulder-gap-guide0900.json.gz','prior-five-shoulder-residual0900.json.gz']
if cmd=='pack':
 out=[]
 for name in files:
  b=(D/name).read_bytes();raw=gzip.decompress(b);parts=[]
  for i in range(0,len(b),150000):
   z=b[i:i+150000];p=D/(name+f'.part{i//150000:02d}');p.write_bytes(z);parts.append({'name':p.name,'bytes':len(z),'sha':H(z)})
  out.append({'file':name,'gzipSHA':H(b),'rawSHA':H(raw),'parts':parts})
 P.write_text(json.dumps(out,indent=2))
else:
 assert cmd=='restore'
 for a in json.load(open(P)):
  v=[]
  for x in a['parts']:
   b=(D/x['name']).read_bytes();assert H(b)==x['sha'] and len(b)==x['bytes'];v.append(b)
  b=b''.join(v);assert H(b)==a['gzipSHA'] and H(gzip.decompress(b))==a['rawSHA'];(D/a['file']).write_bytes(b);print('restored',a['file'])
