"""Transport exact verified small reference material NPZ into the durable research branch.
Only the previously independently validated q1.4 source and a=.02 diagnostic pose;
no new numerical experiment or publication.
"""
from pathlib import Path as P
import hashlib,base64,json
A=next(x.parent for x in P('/tmp/seed1300').rglob('receipt.json'))/'quality'
rows=[]
for name,sha in [('rest.npz','bb4e3756106c842f86afb2c26cfc68d70150e425c696d899cef56729f85c3256'),('pose-a0.02.npz','6cd627b661f0905d6636d9bf21fee177c0e8b35b8864f7b76b49473f68909aa7')]:
 data=(A/name).read_bytes();assert hashlib.sha256(data).hexdigest()==sha
 b=base64.b64encode(data).decode();chunks=[b[i:i+4096]for i in range(0,len(b),4096)]
 print('MATERIAL_ARCHIVE_META',json.dumps({'name':name,'sha256':sha,'bytes':len(data),'chunks':len(chunks)}),flush=True)
 for i,c in enumerate(chunks):print('MATERIAL_ARCHIVE_CHUNK',name,i,c,flush=True)
