"""Derive the same exact measured135° group0 field on original groups
0..6, including all 31 unpinned source vertices and 38 original
triangles. Require identical conservative occupancy and boundary mask,
exact original accepted material and monotone receipts, original
position bytes, and unchanged fixed owners. Independently certify
the derived file and exact source partition next. Not a release."""
from pathlib import Path
import numpy as np,json,hashlib,sys,importlib.util
H=lambda b:hashlib.sha256(b).hexdigest();P=Path(sys.argv[1]);Q=Path(sys.argv[2]);z=np.load(P);q=json.load(open(P.with_suffix('.json')));m=json.load(open(P.with_name(P.stem+'-exact-material.json')));n=json.load(open(P.with_name(P.stem+'-exact-monotone.json')))
assert q['reached']==1 and q['mode']=='fixed' and q['group']==0 and q['fieldSHA']==m['fieldSHA']==n['fieldSHA'] and m['allPassed'] and n['allPassed'] and H(P.read_bytes())==q['fileSHA']
s=importlib.util.spec_from_file_location('g','research/20261231-1000/component-grid1000.py');g=importlib.util.module_from_spec(s);s.loader.exec_module(g)
i=np.flatnonzero(g.grp<=6);j=z['sourceIndices'];assert np.array_equal(np.flatnonzero(g.grp==0),j) and len(i)==len(j)+31
G=json.load(open('research/20270101-0730/lat135-minor-island-coverage0730.json'));assert G['sameRetained'] and G['sameBoundary'] and H(z['retained'].tobytes())==G['withAllSixMinor']['retainedSHA'] and H(z['boundary'].tobytes())==G['withAllSixMinor']['boundarySHA']
t,w=g.weights(g.X[i],z['lo'],z['n'],float(z['step']));pos=(np.einsum('ij,ijk->ik',w,z['field'][t])*g.S).astype('<f4');assert np.array_equal(pos[np.searchsorted(i,j)],z['position']) and H(z['position'].tobytes())==q['positionSHA']
assert set(i).intersection(g.ids)==set(j).intersection(g.ids)
data={k:z[k] for k in z.files};data.update(sourceIndices=i,position=pos)
np.savez_compressed(Q,**data);q1={**q,'scope':__doc__,'sourceGroups':list(range(7)),'baseFieldFileSHA':q['fileSHA'],'fileSHA':H(Q.read_bytes()),'positionSHA':H(pos.tobytes()),'sourceAllSixMinorCoverageSHA':H(Path('research/20270101-0730/lat135-minor-island-coverage0730.json').read_bytes()),'releaseReady':False};Q.with_suffix('.json').write_text(json.dumps(q1,indent=2));print(q1['fileSHA'],len(i),flush=True)
