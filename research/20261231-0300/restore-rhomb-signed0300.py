from pathlib import Path
import json,base64,zlib,hashlib,struct,sys
D=Path(sys.argv[1]);a=int(sys.argv[2]);source=Path(sys.argv[3]);out=Path(sys.argv[4]);q=next(x for x in json.load(open(D/'rhomb-signed-guard-deltas0300.json'))['rows']if x['angle']==a);H=lambda b:hashlib.sha256(b).hexdigest();b=source.read_bytes();assert H(b)==q['baseSHA'];z=zlib.decompress(base64.b64decode(q['data']));assert len(z)==q['deltaBytes']and H(z)==q['deltaSHA']and len(z)%16==0;v=bytearray(b);seen=set()
for off in range(0,len(z),16):
 i=struct.unpack_from('<I',z,off)[0];assert i not in seen and 12*i+12<=len(v);seen.add(i);v[12*i:12*i+12]=z[off+4:off+16]
assert len(seen)==q['changedVertices']and H(v)==q['candidateSHA'];out.write_bytes(v);print('Exact signed-guard rhomb restored',q['candidateSHA'])
