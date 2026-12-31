"""Exact compact all-chart field recovery for selected research candidates.
Store only coefficients and source index-independent masks. No source atlas
duplication or repeated posed vertices. Candidate whole geometry rejected."""
from pathlib import Path
import sys,json,hashlib,zipfile,io,os,importlib.util,numpy as np
prefix=os.environ.get('RECOVERY_NAME','joint-recovery1130');assert prefix in ['joint-recovery1130','oriented-recovery1130','boneguard-recovery1130','dualguard-recovery1130'];P=Path('research/20261231-1130');O=Path('../grid1100');O.mkdir(exist_ok=True)
s=importlib.util.spec_from_file_location('g',Path('research/20261231-1000/component-grid1000.py'));g=importlib.util.module_from_spec(s);s.loader.exec_module(g)
H=lambda b:hashlib.sha256(b).hexdigest()
def rebuild(z,c):
 a={k:z[k]for k in ['lo','n','step','field']};ix=np.flatnonzero(g.grp==c);j,w=g.weights(g.X[ix],a['lo'],a['n'],float(a['step']));pos=(np.einsum('ij,ijk->ik',w,a['field'][j])*g.S).astype('<f4');a['sourceIndices']=ix;a['position']=pos;a['retained']=z['retained'];a['boundary']=z['boundary'];b=io.BytesIO();np.savez_compressed(b,**a);return b.getvalue(),ix,pos
if sys.argv[1]=='pack':
 labels=sys.argv[2:];records=[];bio=io.BytesIO()
 with zipfile.ZipFile(bio,'w',compression=zipfile.ZIP_STORED)as z:
  for label in labels:
   q=json.load(open(O/(label+'.json')));combined=g.X0.copy()
   for r in q['files']:
    f=O/r['file'];data=f.read_bytes();v=np.load(f);coef=io.BytesIO();np.savez_compressed(coef,**{k:v[k]for k in v.files if k not in ['sourceIndices','position']});raw=coef.getvalue();b,ix,pos=rebuild(np.load(io.BytesIO(raw)),r['group']);assert b==data;combined[ix]=pos
    part='coef-'+f.name;z.writestr(part,raw);records.append({'candidate':label,'group':r['group'],'name':f.name,'fieldFileSHA':H(data),'coefSHA':H(raw),'coefFile':part,'fieldSHA':H(v['field'].tobytes()),'positionSHA':H(v['position'].tobytes()),'fullBytes':len(data),'coefBytes':len(raw)})
    e=f.with_name(f.stem+'-exact-material.json')
    if e.exists():z.writestr(e.name,e.read_bytes())
   assert H(combined.tobytes())==q['combinedSHA'];z.writestr(label+'.json',(O/(label+'.json')).read_bytes())
   p=O/(label+'-part')
   for n in ['receipt.json','necessary-contact.json']:
    if (p/n).exists():z.writestr(label+'-part/'+n,(p/n).read_bytes())
 raw=bio.getvalue();parts=[]
 for i in range(0,len(raw),64000):
  f=P/f'{prefix}.part{i//64000:02d}';b=raw[i:i+64000];f.write_bytes(b);parts.append({'file':f.name,'bytes':len(b),'sha256':H(b)})
 out={'scope':__doc__,'archiveSHA':H(raw),'archiveBytes':len(raw),'parts':parts,'records':records,'candidates':labels,'releaseReady':False};(P/(prefix+'.json')).write_text(json.dumps(out,indent=2));print('fields',len(records),'full',sum(x['fullBytes']for x in records),'coefs',sum(x['coefBytes']for x in records),'archive',len(raw),'parts',len(parts))
else:
 a=json.load(open(P/(prefix+'.json')));b=b''
 for r in a['parts']:
  d=(P/r['file']).read_bytes();assert H(d)==r['sha256']and len(d)==r['bytes'];b+=d
 assert H(b)==a['archiveSHA'];combined={k:g.X0.copy()for k in a['candidates']}
 with zipfile.ZipFile(io.BytesIO(b))as z:
  assert z.testzip() is None
  for r in a['records']:
   v=z.read(r['coefFile']);assert H(v)==r['coefSHA'];data,ix,pos=rebuild(np.load(io.BytesIO(v)),r['group']);assert H(data)==r['fieldFileSHA'];(O/r['name']).write_bytes(data);combined[r['candidate']][ix]=pos
  for n in z.namelist():
   member=Path(n);assert not member.is_absolute()and '..'not in member.parts
   if not n.startswith('coef-'):(O/member).parent.mkdir(exist_ok=True,parents=True);(O/member).write_bytes(z.read(n))
 for k,x in combined.items():
  q=json.load(open(O/(k+'.json')));assert H(x.tobytes())==q['combinedSHA'];x.tofile(O/(k+'.f32'))
 print('exact selected mixed joint field recovery passed')
