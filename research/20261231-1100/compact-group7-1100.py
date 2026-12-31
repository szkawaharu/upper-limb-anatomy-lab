"""Store only unique group7 chart coefficients, occupied masks and identity
metadata. Rebuild exact complete field file and original source point
positions from immutable atlas data; no duplicated raw source or posed
vertices. Coefficients are research diagnostics, not release assets."""
from pathlib import Path
import sys,json,hashlib,zipfile,io,importlib.util,numpy as np
P=Path('research/20261231-1100');O=Path('../grid1100');O.mkdir(exist_ok=True)
s=importlib.util.spec_from_file_location('g',Path('research/20261231-1000/component-grid1000.py'));g=importlib.util.module_from_spec(s);s.loader.exec_module(g)
H=lambda b:hashlib.sha256(b).hexdigest()
def rebuild(z):
 a={k:z[k]for k in ['lo','n','step','field']};ix=np.flatnonzero(g.grp==7);j,w=g.weights(g.X[ix],a['lo'],a['n'],float(a['step']));pos=(np.einsum('ij,ijk->ik',w,a['field'][j])*g.S).astype('<f4');a['sourceIndices']=ix;a['position']=pos;a['retained']=z['retained'];a['boundary']=z['boundary'];b=io.BytesIO();np.savez_compressed(b,**a);return b.getvalue()
if sys.argv[1]=='pack':
 labels=sys.argv[2:];records=[];bio=io.BytesIO()
 with zipfile.ZipFile(bio,'w',compression=zipfile.ZIP_STORED)as z:
  for name in labels:
   f=O/(name+'.npz');data=f.read_bytes();v=np.load(f);coef=io.BytesIO();np.savez_compressed(coef,**{k:v[k]for k in v.files if k not in ['sourceIndices','position']});raw=coef.getvalue();assert rebuild(np.load(io.BytesIO(raw)))==data
   part='coef-'+f.name;z.writestr(part,raw);records.append({'name':name,'fieldFileSHA':H(data),'coefSHA':H(raw),'coefFile':part,'fieldSHA':H(v['field'].tobytes()),'positionSHA':H(v['position'].tobytes()),'fullBytes':len(data),'coefBytes':len(raw)})
   for n in [name+'.json',name+'-exact-material.json']:
    if (O/n).exists():z.writestr(n,(O/n).read_bytes())
 raw=bio.getvalue();parts=[]
 for i in range(0,len(raw),64000):
  f=P/f'group7-recovery1100.part{i//64000:02d}';b=raw[i:i+64000];f.write_bytes(b);parts.append({'file':f.name,'bytes':len(b),'sha256':H(b)})
 out={'scope':__doc__,'archiveSHA':H(raw),'archiveBytes':len(raw),'parts':parts,'records':records,'releaseReady':False};(P/'group7-recovery1100.json').write_text(json.dumps(out,indent=2));print('fields',len(records),'full',sum(x['fullBytes']for x in records),'coefs',sum(x['coefBytes']for x in records),'archive',len(raw), 'parts',len(parts))
else:
 a=json.load(open(P/'group7-recovery1100.json'));b=b''
 for r in a['parts']:
  d=(P/r['file']).read_bytes();assert H(d)==r['sha256']and len(d)==r['bytes'];b+=d
 assert H(b)==a['archiveSHA']
 with zipfile.ZipFile(io.BytesIO(b))as z:
  assert z.testzip()is None
  for r in a['records']:
   v=z.read(r['coefFile']);assert H(v)==r['coefSHA'];data=rebuild(np.load(io.BytesIO(v)));assert H(data)==r['fieldFileSHA'];(O/(r['name']+'.npz')).write_bytes(data)
  for n in z.namelist():
   assert Path(n).name==n
   if not n.startswith('coef-'):(O/n).write_bytes(z.read(n))
 print('exact new group7 chart recovery passed')
