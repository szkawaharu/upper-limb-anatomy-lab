"""Lossless field archive: reuse exact previously archived source field and
replace only changed flat scalar values using raw IEEE bytes, not numeric
addition. Preserve key order and verify complete output NPZ byte digest.
No model data or acceptance threshold changes."""
from pathlib import Path
import numpy as np,hashlib,json,base64,sys,tempfile
H=lambda b:hashlib.sha256(b).hexdigest();M=Path('work2300archive/sparse-field2300.json')
def pack():
 rows=[]
 for d,tag,base,bt in [('work2300fit','minslack','work2230advance','bridge'),('work2300transport','holdfit35','work2230advance','bridge'),('work2300transport','minslack','work2300transport','holdfit35')]:
  for p in sorted(Path(d).glob(f'{tag}-*.npz')):
   if p.is_symlink() or ('field-' not in p.name and 'fine-' not in p.name):continue
   q=Path(base)/p.name.replace(tag,bt,1);assert q.is_file();a=np.load(q);b=np.load(p);assert set(a.files)==set(b.files);arrays=[]
   for k in b.files:
    x,y=a[k],b[k];assert x.dtype==y.dtype and x.shape==y.shape and x.dtype.kind in 'fiu';xx=x.reshape(-1).view(np.dtype(f'V{x.dtype.itemsize}'));yy=y.reshape(-1).view(np.dtype(f'V{y.dtype.itemsize}'));idx=np.flatnonzero(xx!=yy);arrays.append({'key':k,'dtype':y.dtype.str,'shape':y.shape,'baseSHA':H(x.tobytes()),'targetSHA':H(y.tobytes()),'indices':idx.tolist(),'raw':base64.b64encode(y.reshape(-1)[idx].tobytes()).decode()})
   rows.append({'base':str(q),'target':str(p),'baseZipSHA':H(q.read_bytes()),'targetZipSHA':H(p.read_bytes()),'targetBytes':p.stat().st_size,'arrays':arrays})
 M.write_text(json.dumps({'scope':__doc__,'rows':rows},indent=1));return rows
def restore(rows,root,verify_only=False):
 root=Path(root);n=0
 for r in rows:
  p=root/r['target'];q=root/r['base'];assert H(q.read_bytes())==r['baseZipSHA'],q
  a=np.load(q);out={}
  for z in r['arrays']:
   k=z['key'];x=a[k].copy();assert tuple(x.shape)==tuple(z['shape']) and x.dtype.str==z['dtype']and H(x.tobytes())==z['baseSHA'];idx=np.asarray(z['indices'],int);v=np.frombuffer(base64.b64decode(z['raw']),dtype=x.dtype);assert len(v)==len(idx)and len(np.unique(idx))==len(idx)
   x.reshape(-1)[idx]=v;assert H(x.tobytes())==z['targetSHA'];out[k]=x
  with tempfile.TemporaryDirectory(dir='/tmp')as dd:
   f=Path(dd)/'output.npz';np.savez_compressed(f,**out);b=f.read_bytes();assert H(b)==r['targetZipSHA']and len(b)==r['targetBytes'],p
   if verify_only:assert H(p.read_bytes())==H(b)
   else:
    p.parent.mkdir(parents=True,exist_ok=True)
    if p.exists():assert H(p.read_bytes())==H(b)
    else:p.write_bytes(b)
  n+=1
 print('verified',n,'exact NPZ archives; original bytes',sum(r['targetBytes']for r in rows),'patch bytes',M.stat().st_size if M.exists()else 0)
if __name__=='__main__':
 if sys.argv[1]=='pack':restore(pack(),'.',True)
 elif sys.argv[1]=='restore':restore(json.load(open(sys.argv[2]))['rows'],sys.argv[3])
