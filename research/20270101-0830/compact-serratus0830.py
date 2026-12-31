"""Recover canonical serratus chart bytes from verified compact field
coefficients and original pinned raw source. Never duplicate atlas/raw
surface geometry. Candidate not accepted whole body."""
from pathlib import Path
import json,hashlib,zipfile,io,sys,numpy as np,importlib.util
D=Path('research/20270101-0830');O=Path('../grid0830');P=O/'serratus';label='serratus-canonical-chart-h12';H=lambda b:hashlib.sha256(b).hexdigest()
s=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(s);s.loader.exec_module(g)
def rebuild(c):
 d={k:c[k]for k in ['lo','n','step','field']};X=np.fromfile(P/'sourceWorld.bin','<f8').reshape(-1,3);proxy=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);world=np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3);r=json.load(open(P/'canonical-source-receipt.json'));assert H(world.tobytes())==r['canonicalSourceWorldSHA'] and H(X.tobytes())==r['approxWorldSHA']
 j,w=g.weights(X/g.S,d['lo'],d['n'],float(d['step']));pos=(np.einsum('ij,ijk->ik',w,d['field'][j])*g.S).astype('<f4');pos[proxy]=world[proxy].astype('<f4');d['sourceIndices']=np.arange(len(X));d['position']=pos
 for k in ['retained','boundary','referenceRotation','staticNodes']:d[k]=c[k]
 b=io.BytesIO();np.savez_compressed(b,**d);return b.getvalue()
mp=D/'serratus-field-recovery0830.json'
if sys.argv[1]=='pack':
 f=O/(label+'.npz');a=np.load(f);q=json.load(open(O/(label+'.json')));assert H(f.read_bytes())==q['fileSHA']
 b=io.BytesIO();np.savez_compressed(b,**{k:a[k]for k in a.files if k not in ['sourceIndices','position']});coef=b.getvalue();assert rebuild(np.load(io.BytesIO(coef)))==f.read_bytes()
 out=io.BytesIO()
 with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED)as z:
  z.writestr('coefficients.npz',coef)
  for k in [label+'.json',label+'-exact-material.json',label+'-exact-monotone.json']:z.writestr(k,(O/k).read_bytes())
 raw=out.getvalue();parts=[]
 for i in range(0,len(raw),60000):
  v=raw[i:i+60000];p=D/f'serratus-field-recovery0830.part{i//60000:02d}';p.write_bytes(v);parts.append({'name':p.name,'sha':H(v),'bytes':len(v)})
 mp.write_text(json.dumps({'scope':__doc__,'archiveSHA':H(raw),'fieldFileSHA':H(f.read_bytes()),'coefSHA':H(coef),'parts':parts},indent=2));print('exact coefficient archive',len(parts),len(raw))
else:
 q=json.load(open(mp));b=[]
 for a in q['parts']:
  d=(D/a['name']).read_bytes();assert H(d)==a['sha']and len(d)==a['bytes'];b.append(d)
 raw=b''.join(b);assert H(raw)==q['archiveSHA']
 with zipfile.ZipFile(io.BytesIO(raw))as z:
  assert z.testzip() is None
  c=z.read('coefficients.npz');assert H(c)==q['coefSHA'];full=rebuild(np.load(io.BytesIO(c)));assert H(full)==q['fieldFileSHA'];(O/(label+'.npz')).write_bytes(full)
  for n in z.namelist():
   assert Path(n).name==n
   if n!='coefficients.npz':(O/n).write_bytes(z.read(n))
 print('exact canonical field recovery passed')
