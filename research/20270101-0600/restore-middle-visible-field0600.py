"""Restore only changed H4 node values atop immutable accepted base
field. Exact binary64 field SHA controls reconstruction; no full duplicate
candidate archive needed."""
from pathlib import Path
import sys,hashlib,numpy as np
R=Path('research/20270101-0600');B=Path('research/20270101-0130/middle-shoulder-gap-b0130.npz');D=Path('../grid1400');D.mkdir(exist_ok=True);tag=sys.argv[1]
H=lambda a:hashlib.sha256(a.tobytes()).hexdigest();z=np.load(B);q=np.load(R/(tag+'-fieldpatch.npz'));Y=z['field'].copy();I=q['indices'];assert H(Y)==str(q['baseSHA']);assert len(I)==len(np.unique(I))and not np.isin(I,z['pinScapula']).any()
Y[I]=q['values'];assert H(Y)==str(q['fieldSHA']);kw=dict(z);kw['field']=Y;np.savez_compressed(D/(tag+'.npz'),**kw);print('restored',tag,len(I),H(Y))
