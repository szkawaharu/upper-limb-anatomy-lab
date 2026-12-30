from pathlib import Path
import json,hashlib,zipfile,io,shutil,sys
D=Path('work0700');O=D/'results';P=D/'render-payload';T=D/'render-stage';old=Path('work0500/render-payload');H=lambda b:hashlib.sha256(b).hexdigest();R=Path('/tmp/stock-trap-high0330/reference')
m=json.load(open(old/'moving-manifest0500.json'));rows=[];new=[];k='v60DeltMid';variants={x.split('=',1)[0]:x.split('=',1)[1]for x in sys.argv[1:]}
assert len(variants)>=2
for r in m['rows']:
 if 'moving'in r['modes']:rows.append({**r,'modes':['moving',*variants]})
f=R/f'{k}-faces.bin';b=f.read_bytes();faceName=f'{k}-faces0700.u32';(P/faceName).write_bytes(b);new.append(P/faceName)
for mode,tag in variants.items():
 a=135;fn=f'{k}-{a}-{mode}0700.f32';p=O/f'{k}-{tag}-{a}.f32';v=p.read_bytes();(P/fn).write_bytes(v);new.append(P/fn);rows.append({'kind':k,'angle':a,'modes':[mode],'file':fn,'facesFile':faceName,'positionSHA':H(v),'facesSHA':H(b),'vertices':len(v)//12,'faces':len(b)//12})
m['rows']=rows;m['scope']='Actual same-body root deformation comparison at135 degree only; source, rig, previous six moving retained.';m['variants']=variants;out=P/'compare-manifest0700.json';out.write_text(json.dumps(m,indent=2));new.append(out)
for r in rows:
 for name in (r['file'],r['facesFile']):
  if not (P/name).exists():shutil.copyfile(old/name,P/name)
z0=io.BytesIO();items=[]
with zipfile.ZipFile(z0,'w',compression=zipfile.ZIP_DEFLATED,compresslevel=9)as z:
 for p in sorted(new):
  b=p.read_bytes();i=zipfile.ZipInfo(p.name,date_time=(2026,12,31,0,0,0));i.compress_type=zipfile.ZIP_DEFLATED;z.writestr(i,b);items.append(dict(file=p.name,bytes=len(b),sha256=H(b)))
b=z0.getvalue();parts=[]
for i in range(0,len(b),240000):
 s=b[i:i+240000];n=f'compare-payload0700.part{i//240000:02d}';(T/n).write_bytes(s);parts.append(dict(file=n,bytes=len(s),sha256=H(s)))
(T/'compare-payload0700.json').write_text(json.dumps(dict(zipSHA=H(b),bytes=len(b),parts=parts,files=items),indent=2));print('pack',len(rows),len(new),len(b),H(b))
