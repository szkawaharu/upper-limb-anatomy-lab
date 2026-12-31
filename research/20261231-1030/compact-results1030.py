"""Compact exact coefficient recovery for selected contact-rejected diagnostics.
Reconstruct all full NPZs, original vertex pose arrays and field hashes from
immutable source hashes and recorded coefficient arrays. Raw source, exact
partition and re-generated witness arrays are not duplicated in this archive."""
from pathlib import Path
import sys,hashlib,json,io,zipfile,numpy as np,importlib.util,gzip
P=Path('research/20261231-1030');O=Path('../grid1000/coupled1030');O.mkdir(exist_ok=True,parents=True);H=lambda b:hashlib.sha256(b).hexdigest()
s=importlib.util.spec_from_file_location('g',Path('research/20261231-1000/component-grid1000.py'));g=importlib.util.module_from_spec(s);s.loader.exec_module(g)
def restore(q,z):
 keys=['lo','n','step','field'];a={k:z[k]for k in keys};ix=np.flatnonzero(g.grp==q['group']);j,w=g.weights(g.X[ix],a['lo'],a['n'],float(a['step']));v=np.einsum('ij,ijk->ik',w,a['field'][j]);a['sourceIndices']=ix;a['position']=(v*g.S).astype('<f4')
 for k in ['retained','boundary']:
  if k in z.files:a[k]=z[k]
 b=io.BytesIO();np.savez_compressed(b,**a);raw=b.getvalue();assert H(raw)==q['sha'],(q['file'],H(raw),q['sha']);return raw,a
if sys.argv[1]=='pack':
 labels=sys.argv[2:];manifest=[];b=io.BytesIO()
 with zipfile.ZipFile(b,'w',compression=zipfile.ZIP_STORED)as z:
  for label in labels:
   q=json.load(open(O/(label+'.json')));combined=g.X0.copy()
   for f in q['files']:
    raw=(O/f['file']).read_bytes();assert H(raw)==f['sha'];v=np.load(io.BytesIO(raw));a={k:v[k]for k in v.files if k not in ['sourceIndices','position']};n=io.BytesIO();np.savez_compressed(n,**a);compact=n.getvalue();reb,A=restore(f,np.load(io.BytesIO(compact)));assert reb==raw;combined[A['sourceIndices']]=A['position']
    cn='compact-'+f['file'];z.writestr(cn,compact);manifest.append({**f,'compact':cn,'compactSHA':H(compact),'fullBytes':len(raw),'compactBytes':len(compact),'candidate':label})
   assert H(combined.tobytes())==q['combinedSHA'];z.writestr(label+'.json',(O/(label+'.json')).read_bytes())
   for sub in [label+'-selection.json',label+'-sliding-distance.json']:
    if (O/sub).exists():z.writestr(sub,(O/sub).read_bytes())
   for f in q['files']:
    name=Path(f['file']).stem+'-exact-material.json'
    if (O/name).exists():z.writestr(name,(O/name).read_bytes())
   for n in ['receipt.json','necessary-contact.json']:
    path=O/(label+'-part')/n
    if path.exists():z.writestr(label+'-part/'+n,path.read_bytes())
   # Full exact intergroup counts and witness identities can be regenerated;
   # retain parent pairs/child IDs only, not all duplicate full fields.
   path=O/(label+'-part')/'intergroup-witness.json.gz'
   if path.exists():
    a=json.load(gzip.open(path));info={k:v for k,v in a.items()if k!='witnesses'};n=np.asarray([r['parents'] for r in a['witnesses']],'<u4');c=np.asarray([r['child'] for r in a['witnesses']],'<u4');u=io.BytesIO();np.savez_compressed(u,parents=n,child=c,meta=np.array(json.dumps(info)));z.writestr(label+'-parent-witness.npz',u.getvalue())
  for sub in ['rigid-witness1030.json','bone-delta-fixed-w0.003.json','bone-delta-adaptive6-fixed-w0.03-adaptive6-slide-w0.03.json']:
   if (O/sub).exists():z.writestr(sub,gzip.compress((O/sub).read_bytes(),mtime=0))
 raw=b.getvalue();parts=[]
 for i in range(0,len(raw),64000):
  q=raw[i:i+64000];f=P/f'recovery1030.part{i//64000:02d}';f.write_bytes(q);parts.append({'file':f.name,'bytes':len(q),'sha':H(q)})
 out={'scope':__doc__,'archiveSHA':H(raw),'archiveBytes':len(raw),'parts':parts,'fields':manifest,'candidates':labels,'releaseReady':False};(P/'recovery1030.json').write_text(json.dumps(out,indent=2));print('source bound exact fields',len(manifest),'full',sum(x['fullBytes'] for x in manifest),'compact',sum(x['compactBytes']for x in manifest),'archive',len(raw),'parts',len(parts))
else:
 a=json.load(open(P/'recovery1030.json'));buf=b''
 for r in a['parts']:
  b=(P/r['file']).read_bytes();assert len(b)==r['bytes'] and H(b)==r['sha'];buf+=b
 assert len(buf)==a['archiveBytes']and H(buf)==a['archiveSHA']
 with zipfile.ZipFile(io.BytesIO(buf))as z:
  assert z.testzip() is None
  for r in a['fields']:
   c=z.read(r['compact']);assert H(c)==r['compactSHA'];raw,_=restore(r,np.load(io.BytesIO(c)));(O/r['file']).write_bytes(raw)
  for n in z.namelist():
   if n.startswith('compact-'):continue
   member=Path(n);assert not member.is_absolute() and '..' not in member.parts;path=O/member;path.parent.mkdir(exist_ok=True,parents=True);v=z.read(n);v=gzip.decompress(v) if n in ['rigid-witness1030.json','bone-delta-fixed-w0.003.json','bone-delta-adaptive6-fixed-w0.03-adaptive6-slide-w0.03.json'] else v;path.write_bytes(v)
  for label in a['candidates']:
   q=json.load(open(O/(label+'.json')));X=g.X0.copy()
   for f in q['files']:
    v=np.load(O/f['file']);X[v['sourceIndices']]=v['position']
   assert H(X.tobytes())==q['combinedSHA'];X.tofile(O/(label+'.f32'))
 print('Exact coefficient/combined candidate recovery complete')
