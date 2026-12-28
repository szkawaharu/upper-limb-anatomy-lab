"""Read-only independent cadaveric shoulder kinematic benchmark source.
Source: Moissenet, BLAB_Roboshoulder_dataset v4, CC BY 4.0,
https://doi.org/10.5281/zenodo.21102041. No model integration or clinical claim."""
from pathlib import Path
import hashlib,zipfile,json,subprocess,re,shutil
W=Path('test-results/v077-roboshoulder-inspect-0330');W.mkdir(parents=True,exist_ok=True)
P=Path('/tmp/v077-roboshoulder-0330');P.mkdir(exist_ok=True)
base='https://zenodo.org/records/21102041/files/'
def get(name,path,expected):
 from urllib.parse import quote
 subprocess.run(['curl','-fsSL','--retry','2','--connect-timeout','20','--max-time','240',base+quote(name)+'?download=1','-o',str(path)],check=True)
 b=path.read_bytes();assert hashlib.md5(b).hexdigest()==expected,(name,len(b),hashlib.md5(b).hexdigest());return {'file':name,'bytes':len(b),'MD5':expected,'SHA256':hashlib.sha256(b).hexdigest()}
report={'scope':__doc__,'releaseReady':False,'sources':[],'files':[]}
def save():(W/'receipt.json').write_text(json.dumps(report,indent=2))
try:
 pdf=P/'description.pdf';report['sources'].append(get('Roboshoulder - Dataset description - v3.pdf',pdf,'f964067d8fdab2ba6db9f322856b88fb'));save()
 if shutil.which('pdftotext'):
  subprocess.run(['pdftotext','-layout',str(pdf),str(W/'description.txt')],check=True)
  print('DESCRIPTION', (W/'description.txt').read_text()[:18000],flush=True)
 z=P/'RS001_R.zip';report['sources'].append(get('RS001_R.zip',z,'29c043876b078d36f7e1299afa318e25'));save()
 with zipfile.ZipFile(z) as a:
  for x in a.infolist():
   d={'name':x.filename,'bytes':x.file_size,'CRC32':f'{x.CRC:08x}'}
   if x.file_size and x.filename.lower().endswith(('.csv','.txt','.tsv','.mot','.trc','.sto','.json','.xml','.m','.dat')) and x.file_size<10_000_000:
    b=a.read(x);d['SHA256']=hashlib.sha256(b).hexdigest()
    d['head']=b[:2000].decode('utf-8',errors='replace').splitlines()[:6]
    # Preserve only tabular kinematic records/landmarks, not volumetric data
    if re.search(r'kinematic|angle|landmark|joint|result|abduction|flexion',x.filename,re.I):
     f=W/'source-tables'/Path(x.filename);f.parent.mkdir(parents=True,exist_ok=True);f.write_bytes(b)
   report['files'].append(d)
 report['complete']=True;save()
 print('FILES',json.dumps(report,ensure_ascii=False)[:30000],flush=True)
finally:save()
