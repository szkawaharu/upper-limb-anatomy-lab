"""Recompute complete local trust-region posterior static separation certificate.
Linear path between exact stored surfaces only, NOT joint movement or all-body propagation."""
from pathlib import Path as P
import numpy as np,json,hashlib
O=P('recovery1229-0800');src=(O/'contact_relax0800.py').read_text();exec(compile(src[:src.index('out=[]')],'exact certificate preparation','exec'))
assert len(unc)==0 and gap0.min()>0
rows=[]
for bulk in[100.,300.]:
 f=O/f'relax-{bulk}-certified.f32';r=json.load(open(O/'relax-audit.json'));q=next(x for x in r['rows']if x['bulk']==bulk and x['tag']=='certified');assert H(f.read_bytes())==q['surfaceSHA']
 V1=np.fromfile(f,'<f4').reshape(-1,3).astype(float)/s;assert np.array_equal(V1[pin],C0[pin]);X1=X0.copy();X1[:len(V)]=V1
 m=np.max(abs(V1-C0));slack1=np.einsum('ij,ij->i',X1[ids],ns)-bs
 assert m<=trust+1e-5 and slack1.min()>0
 samples=[]
 for a in [0.,.25,.5,.75,1.]:
  U=(1-a)*C0+a*V1;h,u,_=enumerate_pairs(U[F],B[BF]);assert not h and not u;samples.append({'alpha':a,'posteriorPairs':0,'unresolved':0})
 rows.append({'bulk':bulk,'surfaceSHA':q['surfaceSHA'],'trustAxisMaxMm':float(m),'startSlackMinMm':float(gap0.min()),'endSlackMinMm':float(slack1.min()),'certificateRows':len(ids),'uncertifiedNearPairs':len(unc),'exactSampleIntersections':samples,'continuousStaticLinearSegmentCertified':True})
 print(rows[-1],flush=True)
np.savez_compressed(O/'relax-posterior-certificates.npz',vertexIndices=ids,axes=ns,support=bs)
f=O/'relax-posterior-certificates.npz';(O/'relax-certificate-proof.json').write_text(json.dumps({'scope':'All potential overlapping triangle pairs under per-coordinate trust range certified by fixed separating axes; endpoints and linear interpolation no posterior triangle intersection, numerical static path only; not other muscles or actual motion','rows':rows,'constraintSHA':H(f.read_bytes()),'releaseReady':False},indent=2))
