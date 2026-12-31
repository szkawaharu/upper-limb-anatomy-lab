"""Exact dyadic localized H2 field with boundary exactly equal to global
H4 interpolation; optimized interior binary64 nodes replace only the
changed free nodes. Verify local material and true owner high separately.
"""
from pathlib import Path
import json,numpy as np,hashlib
D=Path('../grid1400');G=Path('../grid1500');H=lambda b:hashlib.sha256(b).hexdigest()
tag='middle-last-local-h2-1600';z=np.load(G/(tag+'.npz'));r=json.load(open(G/(tag+'.json')));a=np.load(D/(r['seed']+'.npz'));node=np.indices(tuple(z['n'])).reshape(3,-1).T*2+z['lo']
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(node,a['lo'],a['n'],4.);tw=np.rint(w*2).astype(int);assert np.array_equal(tw,w*2)and np.all(tw.sum(1)==2)
base=np.einsum('ij,ijk->ik',w,a['field'][j]);assert np.array_equal(base,z['base']);patch=np.flatnonzero(np.any(base!=z['field'],axis=1));assert set(patch)<=set(z['free']) and not np.isin(patch,z['fixed']).any();br=[float(x).as_integer_ratio()for x in a['field'].ravel()];pr=[float(x).as_integer_ratio()for x in z['field'][patch].ravel()];den=max(max(d for _,d in br)*2,max([d for _,d in pr]or[1]));assert all(den%(2*d)==0 for _,d in br)and all(den%d==0 for _,d in pr);B=np.array([v*(den//(2*d))for v,d in br],dtype=object).reshape(-1,3);I=np.zeros_like(node,dtype=object)
for i in range(4):I+=tw[:,i,None]*B[j[:,i]]
for i,k in enumerate(patch):I[k]=[v*(den//d)for v,d in pr[3*i:3*i+3]]
boundary=np.flatnonzero(((node==node.min(0))|(node==node.max(0))).any(1));assert not np.isin(patch,boundary).any()
# every H2 tetra exactly nested in a coarse H4 simplex, so boundary
# triangles are restrictions of the exact parent field.
v0=np.indices(tuple(z['n']-1)).reshape(3,-1).T;import itertools
V=[]
for order in itertools.permutations(range(3)):
 v=np.repeat(v0[:,None,:],4,axis=1)
 for a0 in range(3):v[:,a0+1:,:]+=np.eye(3,dtype=int)[order[a0]]
 V.append(v)
V=np.concatenate(V);shift=np.rint((z['lo']-a['lo'])/2).astype(int);assert np.array_equal(a['lo']+2*shift,z['lo']);V=V+shift;c=V.sum(1)//8;u=V-2*c[:,None,:];assert (u>=0).all()and(u<=2).all();order=np.argsort(-u.sum(1),axis=1,kind='stable');q=np.take_along_axis(u,order[:,None,:],axis=2);assert(q[:,:,:-1]>=q[:,:,1:]).all()
Y=np.array([[int(x)/den for x in row]for row in I]);assert np.array_equal(Y,z['field'])
name=tag+'-hybrid1600';p=G/(name+'-integers.json');p.write_text(json.dumps(dict(den=den,I=[[int(v)for v in x]for x in I]),separators=(',',':')))
np.savez_compressed(G/(name+'-meta.npz'),lo=z['lo'],n=z['n'],step=z['step'],field=Y,referenceRotation=z['referenceRotation'])
rec=dict(scope=__doc__,tag=tag,globalFieldSHA=H(a['field'].tobytes()),localIntegerSHA=H(p.read_bytes()),patchNodes=len(patch),boundaryNodes=len(boundary),allBoundaryExactNested=True,allFineTetsNestedExact=len(V),maxRoundedDifference=0,releaseReady=False);(G/'local-h2-exact-field1600.json').write_text(json.dumps(rec,indent=2));print(rec)
