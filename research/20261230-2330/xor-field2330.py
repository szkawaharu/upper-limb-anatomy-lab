"""Lossless bytewise XOR field recovery. A previously archived exact NPZ
supplies array bytes; the difference is XOR, not floating arithmetic.
Restore complete NPZ bytes including key order, shape, dtype and full SHA.
No source or verification criterion changes."""
from pathlib import Path
import numpy as np,hashlib,json,zipfile,sys,tempfile
H=lambda b:hashlib.sha256(b).hexdigest();O=Path('work2330archive/xor-fields2330.zip')
def listpairs():
 pairs=[];seen=set()
 def add(d,t,b,bt,m,a):
  for k in ['main','local','fine']:
   n=f'fine-{m}-{a}.npz'if k=='fine'else f'field-{m}-{a}-{k}.npz';p=Path(d)/(t+'-'+n);q=Path(b)/(bt+'-'+n)
   if p.is_file() and q.is_file()and str(p) not in seen:seen.add(str(p));pairs.append((q,p))
 def diffangle(d,t,m,a):
  b=Path('work2300fit'if m=='fixed'else'work2300transport')
  for k in ['main','local','fine']:
   n=f'fine-{m}-{a}.npz'if k=='fine'else f'field-{m}-{a}-{k}.npz';n0=f'fine-{m}-1.234375.npz'if k=='fine'else f'field-{m}-1.234375-{k}.npz';p=Path(d)/(t+'-'+n);q=b/('minslack-'+n0)
   if p.is_file()and q.is_file()and str(p)not in seen:seen.add(str(p));pairs.append((q,p))
 for m in ['fixed','slide']:
  diffangle('work2330next','hold',m,'1.25');add('work2330next','holdfit35','work2330next','hold',m,'1.25');add('work2330next','minslack','work2330next','holdfit35',m,'1.25')
  add('work2330raw','holdfit35','work2330next','hold',m,'1.25');add('work2330raw','minslack','work2330raw','holdfit35',m,'1.25')
  add('work2330normal','hold','work2330next','hold',m,'1.25');add('work2330normal','holdfit00','work2330normal','hold',m,'1.25');add('work2330normal','holdfit35','work2330normal','holdfit00',m,'1.25');add('work2330normal','minslack','work2330normal','holdfit35',m,'1.25')
  add('work2330second','holdfit35','work2330next','minslack',m,'1.25');add('work2330second','minslack','work2330second','holdfit35',m,'1.25')
  diffangle('work2330advance','bridge',m,'1.2265625')
 return pairs
def pack():
 rows=[]
 with zipfile.ZipFile(O,'w',zipfile.ZIP_DEFLATED,compresslevel=9)as z:
  for i,(p,q)in enumerate(listpairs()):
   a=np.load(p);b=np.load(q);assert set(a.files)==set(b.files);arrays=[]
   for k in b.files:
    x,y=a[k],b[k];assert x.dtype==y.dtype and x.shape==y.shape;X=x.tobytes();Y=y.tobytes();v=np.bitwise_xor(np.frombuffer(X,np.uint8),np.frombuffer(Y,np.uint8)).tobytes();n=f'{i:03d}/{k}.xor';z.writestr(n,v);arrays.append({'key':k,'dtype':y.dtype.str,'shape':list(y.shape),'baseSHA':H(X),'targetSHA':H(Y),'xorSHA':H(v),'file':n})
   rows.append({'base':str(p),'target':str(q),'baseZipSHA':H(p.read_bytes()),'targetZipSHA':H(q.read_bytes()),'targetBytes':q.stat().st_size,'arrays':arrays})
  z.writestr('manifest.json',json.dumps({'scope':__doc__,'rows':rows},indent=1))
 return rows
def restore(archive,root,verify=False):
 root=Path(root);n=0
 with zipfile.ZipFile(archive)as z:
  assert z.testzip()is None;r=json.loads(z.read('manifest.json'))
  for e in r['rows']:
   p=root/e['base'];q=root/e['target'];assert H(p.read_bytes())==e['baseZipSHA'],p;a=np.load(p);out={}
   for t in e['arrays']:
    x=a[t['key']];b=x.tobytes();v=z.read(t['file']);assert H(b)==t['baseSHA'] and H(v)==t['xorSHA'] and x.dtype.str==t['dtype']and list(x.shape)==t['shape'];y=np.bitwise_xor(np.frombuffer(b,np.uint8),np.frombuffer(v,np.uint8)).tobytes();assert H(y)==t['targetSHA'];out[t['key']]=np.frombuffer(y,np.dtype(t['dtype'])).reshape(t['shape']).copy()
   with tempfile.TemporaryDirectory(dir='/tmp')as tmp:
    f=Path(tmp)/'x.npz';np.savez_compressed(f,**out);b=f.read_bytes();assert H(b)==e['targetZipSHA']and len(b)==e['targetBytes'],q
    if verify or q.exists():assert H(q.read_bytes())==H(b),q
    else:q.parent.mkdir(parents=True,exist_ok=True);q.write_bytes(b)
   n+=1
 print('field archives',n,'original bytes',sum(e['targetBytes']for e in r['rows']),'xor zip bytes',Path(archive).stat().st_size)
if __name__=='__main__':
 if sys.argv[1]=='pack':pack();restore(O,'.',True)
 elif sys.argv[1]=='restore':restore(Path(sys.argv[2]),sys.argv[3])
