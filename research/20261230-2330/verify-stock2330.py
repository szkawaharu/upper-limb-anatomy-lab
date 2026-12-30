from pathlib import Path
import json,hashlib,gzip
D=Path('work2330rig');R=Path('/tmp/stock-native2330-merge');H=lambda b:hashlib.sha256(b).hexdigest();raw=(R/'receipt.json').read_bytes();r=json.loads(raw);old=json.load(gzip.open('work2230recover/initial/work2200rig/stock-merged-receipt2200.json.gz'));assert r['allPassed']and not r['failures']and r['source']==old['source'] and len(r['source'])==17 and len(r['poses'])==11;oldp={x['angle']:x for x in old['poses']};newRig=json.load(open(D/'rig-merged2330.json'));matched=0;new=[];files=[]
for q in r['source']:
 for k,p in q['files'].items():
  b=(R/'reference'/p['name']).read_bytes();assert H(b)==p['sha'];files.append(p['sha'])
for x in r['poses']:
 a=x['angle'];assert x['meta']['bones']==newRig[f'{a:.12g}']and len(x['files'])==17
 for k,f in x['files'].items():
  b=(R/f['name']).read_bytes();assert H(b)==f['sha'];files.append(f['sha'])
  if a in oldp:assert f['sha']==oldp[a]['files'][k]['sha'];matched+=1
 if a not in oldp:new.append(a)
(D/'stock-next-receipt2330.json.gz').write_bytes(gzip.compress(raw,mtime=0));o={'scope':'Exact source identity and historical stock anchor replay on actual rig; new poses offline CPU module replay, not fresh actual rendered stock or clinical/device proof.','sourceMuscles':17,'poses':len(r['poses']),'historicalArraysBitwise':matched,'newAngles':new,'allFileBytesVerified':len(files),'receiptSHA':H(raw),'rigProof':json.load(open(D/'rig-next-proof2330.json')),'releaseReady':False};(D/'stock-next-proof2330.json').write_text(json.dumps(o,indent=2));print(o)
