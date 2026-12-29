from pathlib import Path as P
import zipfile,tarfile,hashlib,json,subprocess,collections,io
H=lambda b:hashlib.sha256(b).hexdigest()
root=P('replay'); root.mkdir(exist_ok=True)
expected=json.load(open('repo/research/v077-20261227-2130-archive-recovery-summary.json'))
hashes={x['archive']:x['sha256'] for x in expected['supplementaryRestore']}
hashes.update({p.name:'a621653adc49841e99a7a9e3e66777d14fc41c8ba01bb1df78b76d7da0eb9c8d' for p in P('library26').glob('*可逆*')})
receipt={}
def write(n,b,source):
 p=P(n);assert not p.is_absolute() and '..' not in p.parts
 q=root/p;q.parent.mkdir(parents=True,exist_ok=True)
 if q.exists():
  if q.read_bytes()==b:return 'match'
  a=root/'conflicts'/source/p;a.parent.mkdir(parents=True,exist_ok=True);a.write_bytes(b);return 'conflict'
 q.write_bytes(b);return 'new'
for p in sorted(P('library26').glob('*.zip')):
 if p.name not in hashes:continue
 h=H(p.read_bytes());assert h==hashes[p.name],(p,h,hashes[p.name]);z=zipfile.ZipFile(p)
 cnt=collections.Counter()
 if 'checkpoint1730.tar.zst' in z.namelist():
  tar=subprocess.check_output(['zstd','-d','-c'],input=z.read('checkpoint1730.tar.zst'))
  tf=tarfile.open(fileobj=io.BytesIO(tar))
  names=tf.getnames(); print('1730 MANIFEST',[(n,tf.getmember(n).size)for n in names if 'manifest' in n.lower()],flush=True)
  meta=json.loads(tf.extractfile('MANIFEST1730.json').read());
  for m in tf.getmembers():
   if m.isfile():
    b=tf.extractfile(m).read()
    if m.name in meta:
     r=meta[m.name];assert H(b)==r['sha256'] and len(b)==r['bytes']
    cnt[write(m.name,b,p.stem)]+=1
 else:
  ns=[n for n in z.namelist() if n.endswith('MANIFEST.json') or n.startswith('MANIFEST') or n=='members.json']
  m=json.loads(z.read(ns[-1])); ms=m.get('members',m.get('files',m)) if isinstance(m,dict) else m
  if isinstance(ms,list):ms={x.get('name',x.get('path')):x for x in ms}
  for n,row in ms.items():
   if n not in z.namelist():continue
   b=z.read(n);sha=row.get('sha256',row.get('sha'));assert H(b)==sha and len(b)==row.get('bytes',row.get('size',len(b))),(n,sha)
   if '可逆' in p.name:
    if not n.startswith('files/'):continue
    n=n[6:]
   cnt[write(n,b,p.stem)]+=1
 receipt[p.name]={'sha':h,'counts':dict(cnt)};print(p.name,cnt,flush=True)
(root/'stage-receipt0500.json').write_text(json.dumps(receipt,ensure_ascii=False,indent=2))
