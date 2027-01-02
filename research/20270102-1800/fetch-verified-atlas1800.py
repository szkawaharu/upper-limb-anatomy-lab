import json,hashlib,subprocess,concurrent.futures,pathlib
p=pathlib.Path('/tmp/atlas0530');p.mkdir(exist_ok=True);doc=json.load(open('research/20261231-0330/atlas-receipt0330.json'));base='https://raw.githubusercontent.com/Kevin-Mattheus-Moerman/BodyParts3D/'+doc['sha']+'/assets/BodyParts3D_data/stl/'
def get(r):
 f=p/(r['id']+'.stl'); tmp=f.with_suffix('.tmp'); valid=lambda fn:fn.exists() and fn.stat().st_size==r['bytes'] and hashlib.sha256(fn.read_bytes()).hexdigest()==r['sha256']
 if not valid(f):
  subprocess.run(['curl','-fLsS','--retry','2','--max-time','90',base+f.name,'-o',str(tmp)],check=True)
  assert valid(tmp), f; tmp.rename(f)
 return r['id']
with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
 for i,task in enumerate(concurrent.futures.as_completed([pool.submit(get,r) for r in doc['verified']])):
  print(i+1,task.result(),flush=True)
