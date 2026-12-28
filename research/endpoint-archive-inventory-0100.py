"""Read only, search existing research portable archives for exact named/hash
endpoint references. No reconstruction or candidate adoption."""
import pathlib,subprocess,collections,re,json,base64,zlib,hashlib
P=pathlib.Path
paths=subprocess.check_output(['git','ls-tree','-r','--name-only','HEAD'],text=True).splitlines()
target={'cd9d0186dac87e61d4cea8ad108f745b9135f5418e5c73454ab798eee2c9c472':'neutral-rest-reference','5ec0c89977e7cf03b9dfa73fcd560cfecd188e23bdc8114d6212540a0a5211ba':'exact-90','56b0e6953c9ad851ff0b7ff7c6cb31ba03fbbab0fe8768a827e79ce98147dc8e':'source-base-npz','2bd2520dd4a0c39829017f7ec85e9aacb8a08457dce2e0d1cb8e793c43f5a1a5':'owner-base-npz'}
need=list(target)+['stock-refined-0-270-p90-trap.f32','native-upper-90-selected.f32','0900-p57-0-79.5-merged-geometry.npz','upper-centroid-smooth-increment-1-gate-1.npz']
groups=collections.defaultdict(list)
for path in paths:
 if not path.startswith('research/') or not re.search(r'202612(26|27|28|29)',path):continue
 if not re.search(r'fixture|native|endpoint|source|archive|payload|geometry',path,re.I):continue
 ma=re.search(r'(.*?)(?:-part-?)(\d+)\.(json|txt)$',path)
 if ma:groups[(ma[1],ma[3])].append((int(ma[2]),path))
scanned=[];hits=[];found=[]
def H(b):return hashlib.sha256(b).hexdigest()
def extract(x,where):
 if isinstance(x,dict):
  sh=x.get('sha256',x.get('sha',x.get('targetSHA')))
  nm=x.get('name',x.get('path',where[-1]if where else ''))
  if sh in target:
   z=x.get('data');d={'name':nm,'sha':sh,'tag':target[sh],'where':where,'hasData':isinstance(z,str),'bytes':x.get('bytes',x.get('size'))};hits.append(d)
   if isinstance(z,str):
    try:
     a=base64.b64decode(z);a=zlib.decompress(a);d['actualSHA']=H(a);d['actualBytes']=len(a)
     if H(a)==sh:found.append(d);o=P('test-results/v077-endpoint-archive-inventory-0100');o.mkdir(parents=True,exist_ok=True);(o/(target[sh]+'.bin')).write_bytes(a)
    except Exception as e:d['decodeError']=str(e)
  for k,v in x.items():
   if k not in ('data','base64','content') and isinstance(v,(dict,list)):extract(v,where+[k])
 elif isinstance(x,list):
  for i,v in enumerate(x):
   if isinstance(v,(dict,list)):extract(v,where+[str(i)])
for (stem,ext),files in sorted(groups.items()):
 files=sorted(files)
 if sum(P(p).stat().st_size for _,p in files)>16000000:continue
 try:
  if ext=='json':
   xs=[json.loads(P(p).read_text())for _,p in files]
   if not all(isinstance(x.get('data'),str)for x in xs):continue
   enc=''.join(x['data']for x in xs)
  else:enc=''.join(P(p).read_text().strip()for _,p in files)
  z=base64.b64decode(enc);d=zlib.decompressobj();raw=d.decompress(z,40000000)
  if not d.eof:continue
  matched=[x for x in need if x.encode()in raw]
  scanned.append([stem,len(raw)])
  if matched:
   obj=json.loads(raw);hits.append({'stem':stem,'foundTerms':matched,'rawBytes':len(raw),'sha':H(raw)});extract(obj,[stem])
 except Exception as e:pass
out={'groupsConsidered':len(groups),'scanned':len(scanned),'hits':hits,'exactRawFound':found,'releaseReady':False}
o=P('test-results/v077-endpoint-archive-inventory-0100');o.mkdir(parents=True,exist_ok=True);(o/'receipt.json').write_text(json.dumps(out,indent=2));print('ENDPOINT_ARCHIVE_INVENTORY '+json.dumps(out,separators=(',',':')),flush=True)
