"""Derive exact sparse source-index/bone optimization witness union from the
saved independently audited 90-degree point-depth ledger. No source changes."""
from pathlib import Path
import numpy as np,gzip,json,hashlib
P=Path('research/20261231-1130');D=Path('../grid1130');D.mkdir(exist_ok=True)
p=P/'bone-source-ledger1130.json.gz';meta=json.load(open(P/'bone-source-summary1130.json'));assert hashlib.sha256(p.read_bytes()).hexdigest()==meta['ledgerSHA']
a=json.load(gzip.open(p));ij=sorted({(x['idx'],x['bone'])for x in a});assert len(ij)==1583
np.savez_compressed(D/'bone-ledger-points1130.npz',indices=np.array([x[0]for x in ij]),bone=np.array([x[1]for x in ij]));print('exact source-linked sparse union reconstructed',len(ij))
