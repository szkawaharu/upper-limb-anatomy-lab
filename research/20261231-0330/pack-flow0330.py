from pathlib import Path
import json,hashlib,zipfile
D=Path('work0330');O=D/'stage/research/20261231-0330';P=D/'flow-payload';A=D/'payload';H=lambda b:hashlib.sha256(b).hexdigest();rows=[]
for mode,angles,model in [('slab',[30,60],'slab-centers-curl'),('dynamic',[30,60,90],'dynslab-centroids-middle')]:
 for a in angles:
  f=D/'results'/f'{model}-{a}.f32';b=f.read_bytes();name=f'{mode}-{a}.f32';(P/name).write_bytes(b);rows.append({'mode':mode,'angle':a,'file':name,'positionSHA':H(b),'bytes':len(b)})
m=json.load(open(A/'trap-compare-manifest.json'));r={'scope':'Analytic div-free global transport diagnostic. Static shapes/owner preserved, mutual contacts remain, no release.','vertices':m['vertices'],'faces':m['faces'],'facesSHA':m['facesSHA'],'rows':rows,'releaseReady':False};(P/'flow-manifest0330.json').write_text(json.dumps(r,indent=2))
with zipfile.ZipFile(D/'flow-payload0330.zip','w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(P.iterdir()):z.write(p,p.name)
b=(D/'flow-payload0330.zip').read_bytes();parts=[]
for i in range(0,len(b),240000):
 v=b[i:i+240000];p=O/f'flow-payload0330.part{i//240000:02d}';p.write_bytes(v);parts.append({'file':p.name,'bytes':len(v),'sha256':H(v)})
q={'zipSHA':H(b),'bytes':len(b),'parts':parts,'files':[{'file':x.name,'sha256':H(x.read_bytes()),'bytes':x.stat().st_size}for x in sorted(P.iterdir())]};(O/'flow-payload0330.json').write_text(json.dumps(q,indent=2));print(len(b),len(parts),H(b),rows)
