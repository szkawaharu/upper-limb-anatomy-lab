"""Read-only inspection of Aliaj et al. healthy in-vivo shoulder dataset,
CC BY 4.0, version v6 https://doi.org/10.5281/zenodo.7542486.
No clinical conclusion, no incorporation of data into app."""
from pathlib import Path
import hashlib,zipfile,json,subprocess,re,csv,io,shutil
W=Path('test-results/v077-active-shoulder-inspect-0330');W.mkdir(parents=True,exist_ok=True)
P=Path('/tmp/v077-active-0330');P.mkdir(exist_ok=True)
def get(name,md):
 p=P/name;subprocess.run(['curl','-fsSL','--retry','2','--connect-timeout','20','--max-time','240','https://zenodo.org/records/7542486/files/'+name+'?download=1','-o',str(p)],check=True);b=p.read_bytes();assert hashlib.md5(b).hexdigest()==md
 return p,{'name':name,'MD5':md,'SHA256':hashlib.sha256(b).hexdigest(),'bytes':len(b)}
out={'scope':__doc__,'sources':[],'sampleFiles':[],'releaseReady':False}
def save():(W/'receipt.json').write_text(json.dumps(out,indent=2))
try:
 p,r=get('README.pdf','844fee963e57f866389d3d520b111e26');out['sources'].append(r)
 if shutil.which('pdftotext'):
  subprocess.run(['pdftotext','-layout',str(p),str(W/'README.txt')],check=True);print('README', (W/'README.txt').read_text()[:24000],flush=True)
 p,r=get('code.zip','bf6619aa8c7df175b1a102c0a997df8b');out['sources'].append(r)
 with zipfile.ZipFile(p)as z:
  out['codeFiles']=z.namelist()
  for n in z.namelist():
   if n.endswith(('.py','.m','.txt','.md')):
    b=z.read(n)
    if len(b)<50000:print('CODE SAMPLE',n,b.decode('utf-8',errors='replace')[:9000],flush=True)
 p,r=get('database.zip','75788589583bdbab5834faee328db247');out['sources'].append(r)
 with zipfile.ZipFile(p)as z:
  out['fileCount']=len(z.namelist())
  subjects=sorted(set(n.split('/')[0]for n in z.namelist()))
  out['firstDepth']=subjects
  out['first100Paths']=z.namelist()[:100]
  cand=[n for n in z.namelist()if re.search(r'(^|[_/])FE([_/]|\.)',n,re.I)and n.lower().endswith('.csv')]
  cand+= [n for n in z.namelist()if re.search(r'landmark|subjects.csv',n,re.I)and n.lower().endswith('.csv')]
  for n in cand[:30]:
   b=z.read(n);out['sampleFiles'].append({'name':n,'bytes':len(b),'SHA256':hashlib.sha256(b).hexdigest(),'firstLines':b[:1200].decode('utf-8',errors='replace').splitlines()[:3]})
  out['FECSVCount']=len(cand);out['complete']=True;save()
 print('ACTIVE_SOURCE',json.dumps(out,ensure_ascii=False)[:50000],flush=True)
finally:save()
