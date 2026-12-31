"""Lossless selected component field recovery without duplicated derived
positions. Restore exact full NPZ bytes and exact original position arrays."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,tempfile
D=Path('research/20261231-1000');R=Path('../grid1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
spec=importlib.util.spec_from_file_location('g',D/'component-grid1000.py');g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
d=json.load(open(D/'selected90-component-material1000.json'));rows=[]
def rebuild(rec,z,out):
 c=rec['group'];ix=np.flatnonzero(g.grp==c);keys=['lo','n','step','field'];a={k:z[k]for k in keys};j,w=g.weights(g.X[ix],a['lo'],a['n'],float(a['step']));V=np.einsum('ij,ijk->ik',w,a['field'][j]);a['sourceIndices']=ix;a['position']=(V*S).astype('<f4')
 for k in ['retained','boundary']:
  if k in z.files:a[k]=z[k]
 np.savez_compressed(out,**a);assert H(out.read_bytes())==rec['fileSHA']
if sys.argv[1]=='pack':
 for q in d['rows']:
  for r in q['fields']:
   if any(x['file']==r['file']for x in rows):continue
   p=R/r['file'];z=np.load(p);assert H(p.read_bytes())==r['fileSHA'];a={k:z[k]for k in z.files if k not in ['sourceIndices','position']};o=D/('compact-'+r['file']);np.savez_compressed(o,**a)
   r0={**r,'compact':o.name,'compactSHA':H(o.read_bytes()),'fullBytes':p.stat().st_size,'compactBytes':o.stat().st_size}
   with tempfile.TemporaryDirectory(dir='/tmp')as t:rebuild(r0,np.load(o),Path(t)/'field.npz')
   rows.append(r0)
 (D/'compact-fields1000.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2));print('exact restored',len(rows),'full bytes',sum(x['fullBytes']for x in rows),'compact bytes',sum(x['compactBytes']for x in rows))
else:
 for r in json.load(open(D/'compact-fields1000.json'))['rows']:
  p=D/r['compact'];assert H(p.read_bytes())==r['compactSHA'];o=R/r['file'];rebuild(r,np.load(p),o)
 print('all full selected NPZs exactly restored')
