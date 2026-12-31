"""Temporary Actions recovery cache for immutable LAT/serratus exact
source partitions and source integer barycentric caches. Do not store
posed candidate fields or duplicate source atlas in repository/Library.
Verify every member, source-proof identities and safe archive paths.
Only exact replay acceleration; no geometry or release claim."""
from pathlib import Path
import hashlib,json,tarfile,io,sys,gzip,os,zstandard as zstd
R=Path.cwd();W=R.parent;D=R/'research/20261231-1400';H=lambda b:hashlib.sha256(b).hexdigest()
names=[
 'grid1200/partition-h12-p000/common-source-partition1200.npz','grid1200/partition-h12-p000/common-source-partition1200.json','grid1200/partition-h12-p000/common-source-partition1200-exact.json.gz',
 'grid1230/common-h12-integer-bary1230.json.gz','grid1230/common-h12-source-mm1230.f64','grid1230/common-h12-integer-receipt1230.json',
 'grid1300/serratus-canonical-partition-h12-p000/serratus-canonical-partition1300.npz','grid1300/serratus-canonical-partition-h12-p000/serratus-canonical-partition1300.json','grid1300/serratus-canonical-partition-h12-p000/serratus-canonical-partition1300-exact.json.gz',
 'grid1300/serratus-h12-integer-bary1300.json.gz','grid1300/serratus-h12-source-mm1300.f64','grid1300/serratus-h12-integer-receipt1300.json']
def verify(root):
 for p,proof,stem in [('grid1200/partition-h12-p000','research/20261231-1200/common-source-partition12-proof1200.json','common-source-partition1200'),('grid1300/serratus-canonical-partition-h12-p000','research/20261231-1300/serratus-canonical-partition-proof1300.json','serratus-canonical-partition1300')]:
  a=json.load(open(root/p/(stem+'.json')));b=json.load(open(R/proof))
  for k in ['sourceSHA','sourceFacesSHA','sourceVertices','sourceFaces','childFaces','parentCoverage','facesSHA','parentsSHA','tetSHA','exactCoordinatesDecodedSHA']:assert a[k]==b[k],(k,a[k],b[k])
  assert a['exactAreaConservedAllNondegenerateCutParents'] and not a['parentEdgePartitionIssues'];assert H((root/p/(stem+'.npz')).read_bytes())==a['arraySHA'];z=(root/p/(stem+'-exact.json.gz')).read_bytes();assert H(z)==a['exactCoordinatesGzipSHA']and H(gzip.decompress(z))==b['exactCoordinatesDecodedSHA']
 for p,stem,proof in [('grid1230','common-h12','research/20261231-1230/fast-common-equivalence1230.json'),('grid1300','serratus-h12','research/20261231-1300/serratus-fast-equivalence1300.json')]:
  suffix='1230'if p=='grid1230'else '1300';a=json.load(open(root/p/(stem+'-integer-receipt'+suffix+'.json')));q=json.load(open(R/proof));b=q['cache']if 'cache'in q else q
  for k in ['rawSHA','sourceMmSHA','sourcePartitionSHA','facesSHA','parentSHA','tetSHA','exactCoordinatesDecodedSHA','materialMaskSHA','boundaryMaskSHA','vertices']:assert a[k]==b[k],(p,k)
  data=(root/p/(stem+'-integer-bary'+suffix+'.json.gz')).read_bytes();assert H(data)==a['cacheSHA'] and H(gzip.decompress(data))==b['rawSHA'];assert H((root/p/(stem+'-source-mm'+suffix+'.f64')).read_bytes())==b['sourceMmSHA']
mode=sys.argv[1];dest=Path(sys.argv[2]);dest.mkdir(exist_ok=True,parents=True)
if mode=='pack':
 verify(W);parts=[];files=[]
 for name in names:
  p=W/name;b=p.read_bytes();files.append({'path':name,'bytes':len(b),'sha256':H(b)})
 bio=io.BytesIO()
 with tarfile.open(fileobj=bio,mode='w',format=tarfile.USTAR_FORMAT)as tf:
  for f in files:
   info=tarfile.TarInfo(f['path']);info.size=f['bytes'];info.mode=0o644;info.mtime=0;tf.addfile(info,io.BytesIO((W/f['path']).read_bytes()))
 data=zstd.ZstdCompressor(level=5).compress(bio.getvalue());limit=16_000_000
 for i in range(0,len(data),limit):
  b=data[i:i+limit];p=dest/f'partition-cache1400.part{i//limit:02d}';p.write_bytes(b);parts.append({'file':p.name,'bytes':len(b),'sha256':H(b)})
 assert len(parts)<=8; q={'scope':__doc__,'archiveSHA':H(data),'tarBytes':len(bio.getvalue()),'bytes':len(data),'files':files,'parts':parts,'releaseReady':False};(dest/'partition-cache1400.json').write_text(json.dumps(q,indent=2));print('cache packed',len(files),len(parts),len(data),flush=True)
else:
 q=json.load(open(dest/'partition-cache1400.json'));assert sorted(x['path']for x in q['files'])==sorted(names);data=b''
 for r in q['parts']:
  p=dest/r['file'];assert p.name==r['file'];b=p.read_bytes();assert len(b)==r['bytes']and H(b)==r['sha256'];data+=b
 assert H(data)==q['archiveSHA']and len(data)==q['bytes'];raw=zstd.ZstdDecompressor().decompress(data,max_output_size=q['tarBytes']);assert len(raw)==q['tarBytes'];files={x['path']:x for x in q['files']};root=Path(sys.argv[3]).resolve()if len(sys.argv)>3 else W
 with tarfile.open(fileobj=io.BytesIO(raw),mode='r')as tf:
  assert sorted(tf.getnames())==sorted(names)
  for name in names:
   m=tf.getmember(name);assert m.isfile();b=tf.extractfile(m).read();assert len(b)==files[name]['bytes']and H(b)==files[name]['sha256'];p=root/name;p.parent.mkdir(parents=True,exist_ok=True)
   if p.exists():assert H(p.read_bytes())==files[name]['sha256']
   else:p.write_bytes(b)
 verify(root);print('both immutable source partition caches verified and restored',flush=True)
