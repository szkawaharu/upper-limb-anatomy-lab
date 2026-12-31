"""Exact recoverable new symmetric-depth field coefficient archives.
Store only XOR against verified initial coefficient arrays plus compact
receipts; regenerate source-bound F32 positions. No source mesh duplicate."""
from pathlib import Path
import numpy as np,json,hashlib,sys,io,zipfile,importlib.util
D=Path('research/20261231-1330');L=Path('../grid1200');O=Path('../grid1300');P=O/'serratus';H=lambda b:hashlib.sha256(b).hexdigest()
s=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(s);s.loader.exec_module(g)
def rebuild(z,Y,kind):
 a={k:z[k]for k in z.files};a['field']=Y
 if kind=='lat':X=g.X
 else:X=np.fromfile(P/'sourceWorld.bin','<f8').reshape(-1,3)/g.S
 j,w=g.weights(X,a['lo'],a['n'],float(a['step']));pos=(np.einsum('ij,ijk->ik',w,Y[j])*g.S).astype('<f4')
 if kind=='serratus':
  proxy=np.fromfile(P/'proxyStatic.bin','u1').astype(bool);world=np.fromfile(P/'canonicalSourceWorld.bin','<f8').reshape(-1,3);r=json.load(open(P/'canonical-source-receipt.json'));assert H(world.tobytes())==r['canonicalSourceWorldSHA'];pos[proxy]=world[proxy].astype('<f4')
 a['position']=pos;b=io.BytesIO();np.savez_compressed(b,**a);return b.getvalue()
def base(mode,kind):
 root=L if kind=='lat'else O;label=f'commoncoarsecover-{mode}-h12-p000-w5'if kind=='lat'else 'serratus-canonical-chart-h12'
 return root,label
def target(mode,kind):return f'symdepth-native-serratus-{mode}-h12-{kind}'
mp=D/'symdepth-recovery1330.json'
if sys.argv[1]=='pack':
 out=io.BytesIO();records=[]
 with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for mode in ['fixed','slide']:
   for kind in ['lat','serratus']:
    root,label=base(mode,kind);b=root/(label+'.npz');bn=np.load(b);t=target(mode,kind);f=root/(t+'.npz');a=np.load(f);q=json.load(open(root/(t+'.json')));assert H(f.read_bytes())==q['fileSHA'] 
    assert a.files==bn.files and all(np.array_equal(a[k],bn[k])for k in a.files if k not in ['field','position'])
    x=np.bitwise_xor(a['field'].view('<u8'),bn['field'].view('<u8')).tobytes();assert rebuild(bn,a['field'],kind)==f.read_bytes()
    name=t+'.xor';z.writestr(name,x);records.append({'mode':mode,'kind':kind,'base':label,'baseSHA':H(b.read_bytes()),'target':t,'targetSHA':H(f.read_bytes()),'xor':name,'xorSHA':H(x),'fieldShape':a['field'].shape})
    for k in [t+'.json',t+'-exact-material.json',t+'-exact-monotone.json']:
     z.writestr(k,(root/k).read_bytes())
 raw=out.getvalue();parts=[]
 for i in range(0,len(raw),60000):
  p=D/f'symdepth-recovery1330.part{i//60000:02d}';b=raw[i:i+60000];p.write_bytes(b);parts.append({'file':p.name,'sha256':H(b),'bytes':len(b)})
 mp.write_text(json.dumps({'scope':__doc__,'archiveSHA':H(raw),'bytes':len(raw),'records':records,'parts':parts},indent=2));print('packed',len(records),len(parts),len(raw))
else:
 q=json.load(open(mp));a=[]
 for r in q['parts']:
  v=(D/r['file']).read_bytes();assert len(v)==r['bytes']and H(v)==r['sha256'];a.append(v)
 raw=b''.join(a);assert H(raw)==q['archiveSHA']and len(raw)==q['bytes']
 with zipfile.ZipFile(io.BytesIO(raw))as z:
  assert z.testzip()is None
  for r in q['records']:
   root,label=base(r['mode'],r['kind']);p=root/(label+'.npz');assert H(p.read_bytes())==r['baseSHA'];bn=np.load(p);x=z.read(r['xor']);assert H(x)==r['xorSHA'];u=np.frombuffer(x,'<u8').reshape(tuple(r['fieldShape']));Y=np.bitwise_xor(bn['field'].view('<u8'),u).view('<f8');full=rebuild(bn,Y,r['kind']);assert H(full)==r['targetSHA'];(root/(r['target']+'.npz')).write_bytes(full)
   for k in [r['target']+'.json',r['target']+'-exact-material.json',r['target']+'-exact-monotone.json']:(root/k).write_bytes(z.read(k))
 print('all four exact source-bound candidate fields reconstructed')
