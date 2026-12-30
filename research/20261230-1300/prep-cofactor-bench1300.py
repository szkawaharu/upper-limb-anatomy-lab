"""Preaggregate source face normals by vertex and affine tetrahedron.
Exact common map transforms area vectors with the cofactor Jacobian.
No current renderer or source geometry mutation."""
from pathlib import Path
import numpy as np,json,hashlib,itertools
B=Path('work1300/final');D=Path('work1300/results/cofactor-bench');D.mkdir(exist_ok=True);p=np.load(B/'compact-common-partition1200.npz');F=p['faces'];T=p['tet'];used=p['used'];S=.00555
x=np.load(B/'conforming-common-fixed1200-diagnostic.npz')['source64'][used]*S
a=x[F];norm=np.cross(a[:,1]-a[:,0],a[:,2]-a[:,0]);assert (T[:,0]>=-1).all()
keys,inv=np.unique(T,axis=0,return_inverse=True)
# Unique (vertex, region) pairs with summed original source area vectors.
pair=np.stack([F.ravel(),np.repeat(inv,3)],1);flat=np.repeat(norm,3,axis=0);order=np.lexsort((pair[:,1],pair[:,0]));pair=pair[order];flat=flat[order];start=np.r_[0,np.flatnonzero(np.any(pair[1:]!=pair[:-1],axis=1))+1];term=pair[start];value=np.add.reduceat(flat,start,axis=0)
g=np.load('work1230/results/constrained-neighbor-fixed-8-0.2-300-0.49-0.171200.npz');n=g['sourceShape'];h=float(g['step']);nodes=np.full((len(keys),2,3),-1,int);codes={int(np.ravel_multi_index(o,(3,3,3))):o for o in itertools.permutations(range(3))}
for i,k in enumerate(keys):
 if k[0]<0:continue
 v=np.array(k[:3],int);o=codes[int(k[3])]
 for ax in o:
  j=v.copy();j[ax]+=1;nodes[i,0,ax]=np.ravel_multi_index(v,tuple(n));nodes[i,1,ax]=np.ravel_multi_index(j,tuple(n));v=j
files={'termVertex.u32':term[:,0].astype('<u4'),'termTet.u32':term[:,1].astype('<u4'),'termNormal.f64':value.astype('<f8'),'nodes.i32':nodes.astype('<i4'),'faces.u32':F.astype('<u4')}
for mode in ['fixed','slide']:
 a=np.load(f'work1230/results/constrained-neighbor-{mode}-8-0.2-300-0.49-0.171200.npz');assert np.array_equal(a['sourceShape'],n);files[mode+'-grid.f64']=a['mapped'].astype('<f8');files[mode+'-pose.f32']=np.fromfile(B/f'compact-common-{mode}1200.f32','<f4')
receipts={}
for name,v in files.items():v.tofile(D/name);receipts[name]=hashlib.sha256(v.tobytes()).hexdigest()
r={'vertices':len(x),'faces':len(F),'usedTetsIncludingOutside':len(keys),'normalTerms':len(term),'stepMm':h,'files':receipts};(D/'manifest.json').write_text(json.dumps(r,indent=2));print(r['vertices'],r['faces'],r['usedTetsIncludingOutside'],r['normalTerms'])
