from pathlib import Path
import json,hashlib,gzip,sys
root=Path(sys.argv[1]);dest=Path(sys.argv[2]);H=lambda b:hashlib.sha256(b).hexdigest();m=json.load(open(root/'cycle-audits0430.json'));parts=[]
for x in m['parts']:
 b=(root/x['file']).read_bytes();assert len(b)==x['bytes'] and H(b)==x['sha256'];parts.append(b)
b=b''.join(parts);assert len(b)==m['bytes'] and H(b)==m['gzipSHA'];json.loads(gzip.decompress(b));dest.parent.mkdir(exist_ok=True,parents=True);dest.write_bytes(b);print('exact audits restored',m['gzipSHA'])
