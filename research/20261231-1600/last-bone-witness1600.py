"""Original source residual clavicle contact witness after local cleanup.
Explicit source simplex support weights, no change to owner groups."""
from pathlib import Path
import sys
s=Path('research/20261231-1530/middle-owner-support-resolution1530.py').read_text()
exec(compile(s[:s.index("rows=[];prime=")],'last-bone-prep','exec'))
tag=sys.argv[1];z=np.load(D/(tag+'.npz'));j,ww=weights(Pts,z['lo'],z['n'],float(z['step']));P0=np.einsum('ij,ijk->ik',ww,z['field'][j]);L=back(P0,cl)
with nd.Mesh(V,Fb)as M:
 def depth(p):
  i=np.flatnonzero(((p>=bl)&(p<=bh)).all(1));d=np.zeros(len(p))
  if len(i):
   ds,_,_,fl,_=M.query(p[i],threads=3);assert not(((fl!=0)&(np.abs(ds)>1e-6)).any());d[i]=np.maximum(-ds,0)
  return d
 d0=depth(Pts);d1=depth(L)
e=d1-d0;bad=np.flatnonzero(e>.1);rows=[]
for i in bad:
 i=int(i);k=j[i];v=ww[i];fixed=np.isin(k,z['pinScapula']);rows.append({'sampleIndex':i,'sourceMm':Pts[i].tolist(),'posedMm':P0[i].tolist(),'sourceDepthMm':float(d0[i]),'posedDepthMm':float(d1[i]),'extraMm':float(e[i]),'trueOwnerSample':bool(trueMask[i]),'supportIndices':k.tolist(),'weights':v.tolist(),'fixedSupport':fixed.tolist(),'freeWeightSum':float(v[~fixed].sum())})
(G/(tag+'-last-bone-witness1600.json')).write_text(json.dumps(dict(scope=__doc__,rows=rows,releaseReady=False),indent=2));print(rows)
