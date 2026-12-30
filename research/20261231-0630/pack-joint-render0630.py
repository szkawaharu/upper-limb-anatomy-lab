from pathlib import Path
import json,hashlib,zipfile,io,shutil,gzip,sys
D=Path('work0630');O=D/'results';P=D/'joint-render-payload';T=D/'joint-render-stage';old=Path('work0500/render-payload');H=lambda b:hashlib.sha256(b).hexdigest();R=Path('/tmp/stock-trap-high0330/reference')
m=json.load(open(old/'moving-manifest0500.json'));rows=[];new=[]
for r in m['rows']:
 if 'moving'in r['modes']:rows.append({**r,'modes':['moving','joint']})
k='v60DeltMid';f=R/f'{k}-faces.bin';b=f.read_bytes();faceName=f'{k}-facesJoint0630.u32';(P/faceName).write_bytes(b);new.append(P/faceName)
for a in (90,135,171):
 fn=f'{k}-{a}-joint0630.f32';p=O/f'{k}-joint-lock1-{a}.f32';v=p.read_bytes();(P/fn).write_bytes(v);new.append(P/fn);rows.append({'kind':k,'angle':a,'modes':['joint'],'file':fn,'facesFile':faceName,'positionSHA':H(v),'facesSHA':H(b),'vertices':len(v)//12,'faces':len(b)//12})
r=json.load(gzip.open('work0330/repo/research/20261231-0200/rig-stock0200-receipt.json.gz'))
for a in (90,171):m['rig'][str(a)]=next(x['bones']for x in r['stockFrames']if x['angle']==a and x['yaw']==315)
m['rows']=rows;m['scope']='Exact stock-relative multi-angle joint-lock1 trial (90/135/171), 30 unchanged; actual prior moving same-body six at30/135, stock neighbors elsewhere.';out=P/'joint-manifest0630.json';out.write_text(json.dumps(m,indent=2));new.append(out)
for r in rows:
 for name in (r['file'],r['facesFile']):
  if not (P/name).exists():shutil.copyfile(old/name,P/name)
z0=io.BytesIO();items=[]
with zipfile.ZipFile(z0,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(new):
  b=p.read_bytes();i=zipfile.ZipInfo(p.name,date_time=(2026,12,31,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;z.writestr(i,b);items.append(dict(file=p.name,bytes=len(b),sha256=H(b)))
b=z0.getvalue();parts=[]
for i in range(0,len(b),240000):
 s=b[i:i+240000];n=f'joint-payload0630.part{i//240000:02d}';(T/n).write_bytes(s);parts.append(dict(file=n,bytes=len(s),sha256=H(s)))
(T/'joint-payload0630.json').write_text(json.dumps(dict(zipSHA=H(b),bytes=len(b),parts=parts,files=items),indent=2));print('pack',len(rows),len(new),len(b),H(b))
