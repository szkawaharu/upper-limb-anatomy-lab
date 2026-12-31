"""Recheck all 2055 lower trapezius true owner vertices using original
source-to-stock mapping. No attachment reassignment. Virtual pin proof
inherited only because same exact raw field is used."""
from pathlib import Path
import numpy as np,json,sys
G=Path('../grid0300');D=Path('../grid1400');R=Path('/tmp/stock-component1000/reference');k='v59TrapLower'
p=np.fromfile('../grid0200/lower-raw/'+k+'-parent.bin','<u4');w=np.fromfile(R/(k+'-weights.bin'),'<f4')
pin=np.flatnonzero(w[p]==0);assert len(pin)==2055 and not (w[p]==1).any()
ids=np.load(G/'lower-lod-all-pose0400.npz')['sourceVertexIds'];assert np.isin(pin,ids).all();ii=np.searchsorted(ids,pin);assert np.array_equal(ids[ii],pin)
for a in (list(map(int,sys.argv[1:])) if len(sys.argv)>1 else [0,30,60,90,135,150,165,171]):
 P=D/(f'lower-lod-all-pose-a{a}-0530-part');q=json.load(open(P/'receipt.json'));raw=D/(q['seed']+'-part');r=json.load(open(raw/'receipt.json'));assert r['ownerFloat32Exact']and r['virtualOwnerFloat32Exact']
 h=np.fromfile(P/'lower-hi.bin','<f4').reshape(-1,3);x=np.fromfile(raw/'lower-hi.bin','<f4').reshape(-1,3);assert np.array_equal(h[ii],x[pin]);q.update(rawOwnerPins=len(pin),ownerFloat32Exact=True,virtualOwnerFloat32Exact=True,virtualOwnerScope='Identical exact field and archived raw certificate; no LOD change to field.')
 (P/'receipt.json').write_text(json.dumps(q,indent=2));print(a,'all 2055 true raw pin high unchanged')
