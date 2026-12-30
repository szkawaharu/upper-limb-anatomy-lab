from pathlib import Path
import json,hashlib,zipfile,io
O=Path('work0830/results/lift');R=Path('work0330/repo/research/20261231-0830');H=lambda b:hashlib.sha256(b).hexdigest();rows=[];data={};tags=['groupLift','arap0.05','arap0.05vol']
for k in ['v60DeltAnt','v60DeltMid','v60DeltPost']:
 f=O/f'{k}-faces.u32';fb=f.read_bytes();data[f.name]=fb
 for tag in tags:
  p=O/f'{k}-{tag}.f32';b=p.read_bytes();data[p.name]=b
  rows.append({'kind':k,'angle':135,'modes':[tag],'file':p.name,'facesFile':f.name,'positionSHA':H(b),'facesSHA':H(fb),'vertices':len(b)//12,'faces':len(fb)//12})
data['manifest0830.json']=json.dumps({'scope':'Research only, same coherent p90 135-degree pose, exact source raw topology. Candidate may fail contact/material gates.','rows':rows,'tags':tags},indent=2).encode()
z=io.BytesIO();items=[]
with zipfile.ZipFile(z,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as zz:
 for k,b in sorted(data.items()):
  i=zipfile.ZipInfo(k,date_time=(2026,12,31,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;zz.writestr(i,b);items.append({'file':k,'bytes':len(b),'sha256':H(b)})
b=z.getvalue();parts=[]
for i in range(0,len(b),240000):
 s=b[i:i+240000];n=f'raw-render0830.part{i//240000:02d}';(R/n).write_bytes(s);parts.append({'file':n,'bytes':len(s),'sha256':H(s)})
(R/'raw-render0830.json').write_text(json.dumps({'zipSHA':H(b),'bytes':len(b),'parts':parts,'files':items},indent=2));print(len(b),H(b),len(parts))
