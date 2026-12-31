"""Exact dyadic nested H8/H4 field variant for local source refinement.
Outside actual H4 patch nodes, use mathematically exact H8 interpolation
instead of rounding each warm node to binary64. Patch values are exactly
the checked H4 candidate binary64 values. New candidate (tiny numerical
differences), never assumed equivalent at contact/visual gates."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,sys
D=Path('../grid1400');G=Path('../grid1500');R=Path('research/20261231-1530');H=lambda b:hashlib.sha256(b).hexdigest()
tag=sys.argv[1]if len(sys.argv)>1 else 'middle-a105-h4-nulllocal1530';base='middle-separate-a105-h8-warm1530-ray3-boneguard1530-boneguard1530'
z=np.load(D/(tag+'.npz'));a=np.load(R/(base+'-compact.npz'));lo=z['lo'];n=z['n'];node=np.indices(tuple(n)).reshape(3,-1).T*4+lo
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(node,a['lo'],a['n'],8.);tw=np.rint(w*2).astype(int);assert np.array_equal(tw,w*2)and np.all(tw.sum(1)==2)
warm=np.einsum('ij,ijk->ik',w,a['field'][j]);patch=np.flatnonzero(np.any(warm!=z['field'],axis=1));br=[float(x).as_integer_ratio()for x in a['field'].ravel()];pr=[float(x).as_integer_ratio()for x in z['field'][patch].ravel()];den=max(max(d for _,d in br)*2,max([d for _,d in pr]or[1]));assert all(den%(2*d)==0 for _,d in br)and all(den%d==0 for _,d in pr)
baseI=np.array([v*(den//(2*d))for v,d in br],dtype=object).reshape(-1,3);I=np.zeros_like(node,dtype=object)
for i in range(4):I+=tw[:,i,None]*baseI[j[:,i]]
for i,k in enumerate(patch):I[k]=[v*(den//d)for v,d in pr[3*i:3*i+3]]
# Independently verify exact coarse-root interpolation for every unpatched node.
unch=np.setdiff1d(np.arange(len(I)),patch);assert len(unch)+len(patch)==len(I)
Y=np.array([[int(v)/den for v in row]for row in I],float);diff=float(np.max(np.abs(Y-z['field'])));assert diff<1e-10
# Save exact integer field temporarily as JSON; durable recipe needs only
# immutable H8 coefficients and patch IDs/values. Node values are dyadic.
name=tag+'-hybrid1600';p=G/(name+'-integers.json');p.write_text(json.dumps({'den':den,'I':[[int(v)for v in x]for x in I]},separators=(',',':')))
q={'scope':__doc__,'tag':tag,'base':base,'baseFieldSHA':H(a['field'].tobytes()),'patchNodes':len(patch),'patchIndexSHA':H(patch.astype('<u4').tobytes()),'patchValueSHA':H(z['field'][patch].tobytes()),'denominator':den,'fineNodes':len(I),'integerFieldSHA':H(p.read_bytes()),'maxRoundedDifferenceMm':diff,'releaseReady':False};(G/(name+'-field.json')).write_text(json.dumps(q,indent=2))
np.savez_compressed(G/(name+'-meta.npz'),lo=lo,n=n,step=4.,referenceRotation=z['referenceRotation'],field=Y,patchIndex=patch,patchValue=z['field'][patch]);print(q)
