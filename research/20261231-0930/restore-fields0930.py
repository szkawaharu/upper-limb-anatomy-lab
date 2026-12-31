"""Verify prior exact accepted fields and restore new candidate grids losslessly."""
from pathlib import Path
import json,hashlib,sys,shutil,importlib.util
R=Path(sys.argv[1]);ROOT=Path(sys.argv[2]);D=Path(sys.argv[3]);H=lambda b:hashlib.sha256(b).hexdigest()
old=json.load(open(R/'../20261231-0030/expected-fast0030.json'));A=ROOT/'work0930anchors';A.mkdir(parents=True,exist_ok=True)
for r in old['rows']:
 a=r['angle'];m=r['mode']
 if a not in (1.25,1.265625,1.28125):continue
 s=ROOT/'lat-recover'/r['fieldDir'];tag=r['fieldTag'];x=f'{a:.12g}'
 import numpy as np
 for k,key in [('main','mapped'),('local','mapped'),('fine','displacement')]:
  n=f'fine-{m}-{x}.npz' if k=='fine' else f'field-{m}-{x}-{k}.npz';p=s/(tag+'-'+n);assert H(np.load(p)[key].tobytes())==r['gridSHA']['fineDisplacement' if k=='fine' else k];shutil.copyfile(p,A/('anchor-'+n))
 p=ROOT/'lat-recover'/r['deltaFile'];assert H(p.read_bytes())==r['deltaSHA'];shutil.copyfile(p,A/f'anchor-delta-{m}-{x}.npz')
q=json.load(open(R/'fields-xor0930.json'));out=b''
for i in q['parts']:
 b=(R/i['file']).read_bytes();assert H(b)==i['sha256'] and len(b)==i['bytes'];out+=b
assert len(out)==q['bytes'] and H(out)==q['zipSHA'];D.mkdir(parents=True,exist_ok=True);f=D/'fields-xor0930.zip';f.write_bytes(out)
spec=importlib.util.spec_from_file_location('xor',R/'xor-field0930.py');mod=importlib.util.module_from_spec(spec);spec.loader.exec_module(mod);mod.restore(f,ROOT)
