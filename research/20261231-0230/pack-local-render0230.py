from pathlib import Path
import json,zipfile,hashlib
D=Path('work0230trap');R=Path('/tmp/stock-trap0230');O=D/'local-render-payload';O.mkdir(exist_ok=True)
H=lambda b:hashlib.sha256(b).hexdigest()
m=json.load(open(D/'payload/trap-compare-manifest.json'));f=(R/'reference/v59TrapUpper-faces.bin').read_bytes();(O/'trap-faces.u32').write_bytes(f)
rows=[]
for a in (30,60):
 b=(D/f'local-12-{a}.f32').read_bytes();(O/f'trap-{a}.f32').write_bytes(b);rows.append({'angle':a,'positionSHA':H(b)})
manifest={'scope':'Source topology local geodesic attenuation, 12 mm radius; diagnostic rejected for new contacts and shape violations. No clinical, physical or release qualification.','vertices':13455,'faces':len(f)//12,'facesSHA':H(f),'rig':m['rig'],'rows':rows}
(O/'trap-compare-manifest.json').write_text(json.dumps(manifest,indent=2))
z=D/'local-render-payload0230.zip'
with zipfile.ZipFile(z,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as out:
 for p in sorted(O.iterdir()):out.write(p,p.name)
q=z.read_bytes();parts=[]
for i in range(0,len(q),240000):
 p=D/f'local-render-payload0230.part{i//240000:02}';b=q[i:i+240000];p.write_bytes(b);parts.append({'file':p.name,'bytes':len(b),'sha256':H(b)})
(D/'local-render-payload0230.json').write_text(json.dumps({'scope':manifest['scope'],'bytes':len(q),'zipSHA':H(q),'parts':parts,'files':[{'file':p.name,'bytes':p.stat().st_size,'sha256':H(p.read_bytes())}for p in sorted(O.iterdir())]},indent=2))
print(len(q),len(parts),H(q))
