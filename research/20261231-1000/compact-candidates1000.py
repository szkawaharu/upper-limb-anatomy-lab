"""Exact bytewise reconstruction of selected extra diagnostic fields; retain
only compact grid coefficients, not duplicated derived source vertices."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util,tempfile
D=Path('research/20261231-1000');R=Path('../grid1000');S=.00555;H=lambda b:hashlib.sha256(b).hexdigest()
spec=importlib.util.spec_from_file_location('g',D/'component-grid1000.py');g=importlib.util.module_from_spec(spec);spec.loader.exec_module(g)
def rebuild(rec,z,out):
 ix=np.flatnonzero(g.grp==rec['group']);a={k:z[k]for k in ['lo','n','step','field']};j,w=g.weights(g.X[ix],a['lo'],a['n'],float(a['step']));V=np.einsum('ij,ijk->ik',w,a['field'][j]);a['sourceIndices']=ix;a['position']=(V*S).astype('<f4')
 for k in ['retained','boundary']:
  if k in z.files:a[k]=z[k]
 np.savez_compressed(out,**a);assert H(out.read_bytes())==rec['fileSHA']
if sys.argv[1]=='pack':
 old={x['file']for x in json.load(open(D/'compact-fields1000.json'))['rows']};rows=[]
 for fn in ['contact-selected90-material1000.json','guarded-selected90-material1000.json']:
  for q in json.load(open(D/fn))['rows']:
   for r in q['fields']:
    if r['file']in old:continue
    old.add(r['file']);p=R/r['file'];z=np.load(p);assert H(p.read_bytes())==r['fileSHA'];a={k:z[k]for k in z.files if k not in ['sourceIndices','position']};f=D/('compact-'+r['file']);np.savez_compressed(f,**a)
    rec={**r,'compact':f.name,'compactSHA':H(f.read_bytes()),'fullBytes':p.stat().st_size,'compactBytes':f.stat().st_size}
    with tempfile.TemporaryDirectory(dir='/tmp')as t:rebuild(rec,np.load(f),Path(t)/'field.npz')
    rows.append(rec)
 (D/'compact-candidates1000.json').write_text(json.dumps({'scope':__doc__,'rows':rows,'releaseReady':False},indent=2));print('exact extra recovered',len(rows),'full',sum(x['fullBytes']for x in rows),'compact',sum(x['compactBytes']for x in rows))
else:
 for r in json.load(open(D/'compact-candidates1000.json'))['rows']:
  p=D/r['compact'];assert H(p.read_bytes())==r['compactSHA'];rebuild(r,np.load(p),R/r['file'])
 print('all full extra NPZs exactly restored')
