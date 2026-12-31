"""Use exact dyadic parent interpolation at all unchanged fine nodes;
changed free local binary64 nodes only. Exact boundary is parent map
with all frozen owner support nodes unchanged. For exact certificates."""
from pathlib import Path
from fractions import Fraction as Q
import numpy as np,json,hashlib,sys,itertools
G=Path('../grid0100');D=Path('../grid1400');T=sys.argv[1];z=np.load(G/(T+'.npz'));a=np.load(D/'trap-ambient-h24-p001-w0-boneguard-neighbor.npz');H=lambda b:hashlib.sha256(b).hexdigest()
n=np.array(z['n']);node=np.indices(tuple(n)).reshape(3,-1).T*3+z['lo'];Y=z['field'];s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
j,w=weights(node,a['lo'],a['n'],24.);tw=np.rint(w*8).astype(int);assert np.array_equal(tw,w*8);AA=[[Q(float(v))for v in row]for row in a['field']];base=[[sum(Q(int(tw[i,k]),8)*AA[j[i,k]][c]for k in range(4))for c in range(3)]for i in range(len(node))];assert len(Y)==len(base)
A=np.array([[float(v)for v in row]for row in base]);assert np.array_equal(A,z['base']);changed=np.flatnonzero(np.any(A!=Y,axis=1));assert np.isin(changed,z['free']).all();I=[tuple(Q(float(v))for v in Y[i])if i in set(changed)else base[i]for i in range(len(base))];den=max(v.denominator for row in I for v in row);assert all(den%v.denominator==0 for row in I for v in row)
# Fine Freudenthal tetra vertices lie in a single closed coarse simplex.
v0=np.indices(tuple(n-1)).reshape(3,-1).T;V=[]
for order in itertools.permutations(range(3)):
 v=np.repeat(v0[:,None,:],4,axis=1)
 for j in range(3):v[:,j+1:,:]+=np.eye(3,dtype=int)[order[j]]
 V.append(v)
V=np.concatenate(V);c=V.sum(1)//32;u=V-8*c[:,None,:];assert (u>=0).all()and(u<=8).all();order=np.argsort(-u.sum(1),axis=1,kind='stable');q=np.take_along_axis(u,order[:,None,:],axis=2);assert(q[:,:,:-1]>=q[:,:,1:]).all()
B=[list(int(v*den)for v in r)for r in I];name=T+'-hybrid1600';p=G/(name+'-integers.json');p.write_text(json.dumps(dict(den=den,I=B),separators=(',',':')))
np.savez_compressed(G/(name+'-meta.npz'),lo=z['lo'],n=n,step=z['step'],field=Y,referenceRotation=z['referenceRotation'])
bd=np.flatnonzero(((node==node.min(0))|(node==node.max(0))).any(1));assert not np.isin(changed,bd).any()
rec=dict(scope=__doc__,tag=T,globalFieldSHA=H(a['field'].tobytes()),localIntegerSHA=H(p.read_bytes()),changedNodes=len(changed),boundaryNodes=len(bd),ownerSupportFixed=True,allFineTetsNestedExact=len(V),releaseReady=False);(G/(T+'-rational-receipt0100.json')).write_text(json.dumps(rec,indent=2));print(rec)
