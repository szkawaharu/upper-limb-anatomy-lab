"""Targeted subdivision of material envelopes on an exact 45-degree remesh.
Classifications use the enclosing interval, never the balanced mass estimate.
This is a bounded diagnostic subset, not a motion or release certificate.
"""
import hashlib,json
from pathlib import Path
import numpy as np
from rtree import index
r=Path('test-results');out=r/'targeted-transfer';out.mkdir()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
p=r/'material'/'reference-density-envelopes.npz'
q=r/'remesh'/'quality-45.npz'
assert sha(p)=='7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2'
assert sha(q)=='d29d81e4c174497c32a5c09b854ca610b6f73536c6f5f9476c378a0c44dcfb82'
with np.load(p,allow_pickle=False) as z:
    nodes=z['nodes'];T=z['tets'];volume=z['posedVolume']
    mlo=z['massLower'];mhi=z['massUpper'];estimate=z['diagnosticBalancedMass']
with np.load(q,allow_pickle=False) as z:
    assert np.array_equal(T,z['tets']) and np.array_equal(nodes,z['nodes'])
    old=z['old45'][z['oldTets']];old_j=z['oldJ45']
src=r/'path'/'remesh-diagnostic-poses.npz'
path_report=json.loads((src.parent/'remesh-motion.json').read_text())
assert path_report['sourceSha256']==sha(p) and not path_report['releaseEligible']
with np.load(src,allow_pickle=False) as z:
    angles=z['angles'];path=z['nodes']
    assert np.array_equal(path[0],nodes.astype('f4'))
def edges(a):return (a[:,1:]-a[:,:1]).swapaxes(1,2)
oi=np.linalg.inv(edges(old))
dens=1/old_j
tol=2e-7
eps=1e-8
pr=index.Property();pr.dimension=3
tree=index.Index(((i,(*a,*b),None) for i,(a,b) in enumerate(zip(old.min(axis=1)-eps,old.max(axis=1)+eps))),properties=pr)
pairs=np.array([(a,b) for a in range(4) for b in range(a+1,4)])
vol={a:np.linalg.det(edges(path[np.where(angles==a)[0].item()].astype(float)[T]))/6 for a in (45,55,90)}
flag45=np.flatnonzero((vol[45]/mhi<.95)|(vol[45]/mlo>1.05))
j55=vol[55]/estimate
flag55=np.flatnonzero((j55<.95)|(j55>1.05))
j90=vol[90]/estimate
score90=np.maximum(np.maximum(.95-j90,j90-1.05),0)*estimate
flag90=np.argsort(-score90)[:32]
selection=np.unique(np.r_[flag45,flag55,flag90])
assert len(flag45) in range(1,51) and len(flag55) in range(1,501) and len(selection)<600
def bary(ids,v):
    a=np.einsum('nij,nkj->nki',oi[ids],v[None]-old[ids,:1],optimize=True)
    return np.concatenate([a,1-a.sum(axis=2,keepdims=True)],axis=2)
def bounds(cell):
    x=nodes[T[cell]]
    ids=np.fromiter(tree.intersection((*tuple(x.min(axis=0)-eps),*tuple(x.max(axis=0)+eps))),dtype=np.int32)
    # Preserve the outer mass intervals as a fallback whenever the old
    # enclosure cannot be narrowed for a partition cell.
    outer=np.array([mlo[cell],mhi[cell]])/volume[cell]
    todo=[(x,ids,0,1.)]
    mass=np.zeros(2);splits=0;ambiguous=0.
    while todo:
        z,ids,depth,w=todo.pop()
        a=bary(ids,z)
        keep=np.all(a.max(axis=1)>=-tol,axis=1)
        poss=ids[keep]
        if len(poss)==0:
            a1,b1=outer
        elif len(poss)==1:
            a1=b1=dens[poss[0]]
        else:
            interior=poss[np.all(a[keep]>tol,axis=(1,2))]
            if len(interior)==1:
                a1=b1=dens[interior[0]]
            else:
                a1,b1=float(dens[poss].min()),float(dens[poss].max())
                if depth<10 and b1-a1>.001:
                    d=z[pairs[:,0]]-z[pairs[:,1]]
                    i,j=pairs[np.argmax(np.einsum('ki,ki->k',d,d))]
                    mid=(z[i]+z[j])*.5
                    left=z.copy();left[i]=mid
                    right=z.copy();right[j]=mid
                    todo.append((left,poss,depth+1,.5*w))
                    todo.append((right,poss,depth+1,.5*w))
                    splits+=1
                    continue
        if b1>a1:ambiguous+=w
        mass+=w*np.array([a1,b1])
    # Clamp by independent coarse bounds only if both enclosures overlap.
    mm=np.array([(mass[0]-1e-9)*volume[cell],(mass[1]+1e-9)*volume[cell]])
    zlo,zhi=max(mlo[cell],mm[0]),min(mhi[cell],mm[1])
    assert zlo<=zhi
    return zlo,zhi,splits,ambiguous
new={int(i):bounds(i) for i in selection}
def sep(a,ids):
    result=[]
    for i in ids:
        i=int(i);lo,hi,k,unc=new[i]
        low,high=vol[a][i]/hi,vol[a][i]/lo
        status='inside' if low>=.95 and high<=1.05 else 'outside' if high<.95 or low>1.05 else 'uncertain'
        result.append(dict(id=i,j=[float(low),float(high)],previousWidth=float(vol[a][i]/mlo[i]-vol[a][i]/mhi[i]),
            newWidth=float(high-low),status=status,splits=k,uncertainCutFraction=unc,
            estimatedRatio=float(vol[a][i]/estimate[i])))
    report=dict(angle=a,selected=len(ids),counts={s:sum(v['status']==s for v in result) for s in ('inside','outside','uncertain')},
        medianWidth=float(np.median([x['newWidth'] for x in result])),rows=result)
    print('TARGETED_TRANSFER '+json.dumps({k:v for k,v in report.items() if k!='rows'},allow_nan=False),flush=True)
    return report
doc=dict(rows=[sep(45,flag45),sep(55,flag55),sep(90,flag90)],anchorMaterialSha256=sha(p),diagnosticPathSha256=sha(src),
         allOtherCellsUnaudited=True,motionCertified=False,releaseEligible=False)
(out/'refinement.json').write_text(json.dumps(doc,allow_nan=False,indent=2)+'\n')
np.savez_compressed(out/'targeted-transfer.npz',ids=selection,
                    bounds=np.array([[new[int(i)][0],new[int(i)][1]] for i in selection]))
