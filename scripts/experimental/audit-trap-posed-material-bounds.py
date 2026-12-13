"""Conservative density envelopes plus diagnostic quadrature on the exact posed remesh.

The old piecewise-affine material density is old rest volume / old posed
volume. Bbox/halfspace exclusions provide an enclosing range, not exact
cut-cell volume. Four-point quadrature is retained as an initial guess;
local material transfer, new motion, and release are not certified here.
"""
from pathlib import Path
import hashlib,json
import numpy as np
from rtree import index
base=Path('test-results')
conform=base/'remesh'/'quality-45.npz'
out=base/'material-bounds';out.mkdir()
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
digest=sha(conform)
assert digest=='d29d81e4c174497c32a5c09b854ca610b6f73536c6f5f9476c378a0c44dcfb82'
with np.load(conform,allow_pickle=False) as d:
    x=d['nodes'];t=d['tets']; f=d['faces']; cls=d['classes']
    old=d['old45'][d['oldTets']]; ov=d['oldRestVolume']; j45=d['oldJ45']
assert len(t)==90983 and len(x)==25591 and len(f)==46402
def edges(p):return (p[:,1:]-p[:,:1]).swapaxes(1,2)
nv=x[t]
oi=np.linalg.inv(edges(old))
ni=np.linalg.inv(edges(nv))
pvol=np.linalg.det(edges(old))/6
newv=np.linalg.det(edges(nv))/6
assert np.all(pvol>0) and np.all(newv>0)
assert np.max(np.abs(pvol/ov-j45))<1e-8
dens=ov/pvol
pad=1e-8
props=index.Property();props.dimension=3
lo=old.min(axis=1)-pad;hi=old.max(axis=1)+pad
tree=index.Index(((i,(*a,*b),None) for i,(a,b) in enumerate(zip(lo,hi))),properties=props)
def bary(inv,p,origin):
    u=np.einsum('...ij,...kj->...ki',inv,p-origin)
    return np.concatenate((u,1-u.sum(axis=-1,keepdims=True)),axis=-1)
density_range=np.empty((len(t),2))
q_density=np.empty(len(t))
candidate_count=np.empty(len(t),np.int32)
counts=dict(candidateEmpty=0,quadratureMissing=0,multiAssignment=0)
ww=np.full((4,4),.1381966011250105)
np.fill_diagonal(ww,.5854101966249685)
tol=2e-7
for k,poly in enumerate(nv):
    ids=np.fromiter(tree.intersection((*tuple(poly.min(axis=0)-pad),*tuple(poly.max(axis=0)+pad))),dtype=np.int32)
    # Interior of any actual overlap is not entirely behind a face plane
    # of either polyhedron; keep borderline pairs. Not a full SAT reject.
    a=bary(oi[ids],poly[None],old[ids,:1])
    b=bary(ni[k],old[ids],poly[None,:1])
    possible=np.all(a.max(axis=1)>=-tol,axis=1)&np.all(b.max(axis=1)>=-tol,axis=1)
    ids=ids[possible]
    if len(ids)==0:
        counts['candidateEmpty']+=1
        raise AssertionError(f'no old candidate for new element {k}')
    candidate_count[k]=len(ids)
    vals=dens[ids]
    density_range[k]=[vals.min()-1e-10,vals.max()+1e-10]
    probes=ww@poly
    ba=bary(oi[ids],probes[None],old[ids,:1])
    signed=ba.min(axis=2)
    best=np.argmax(signed,axis=0)
    min_signed=signed[best,np.arange(4)]
    counts['quadratureMissing']+=int((min_signed<-tol).sum())
    counts['multiAssignment']+=int(((signed>-tol).sum(axis=0)>1).sum())
    v=np.where(min_signed>=-tol,vals[best],vals.mean())
    q_density[k]=v.mean()
    if k%20000==0:
        print('MATERIAL_TRANSFER_PROGRESS '+str(k),flush=True)
mlo,mhi=(density_range*newv[:,None]).T
trial=q_density*newv
assert np.all(mlo<=trial) and np.all(trial<=mhi)
total=float(ov.sum())
assert mlo.sum()<=total<=mhi.sum()
# Enforce the known global mass without making a claim about any one cell.
drift=total-trial.sum()
avail=mhi-trial if drift>0 else trial-mlo
if abs(drift)>1e-10:
    assert abs(drift)<=avail.sum()
    balanced=trial+np.sign(drift)*avail*(abs(drift)/avail.sum())
else:balanced=trial
assert abs(float(balanced.sum())-total)<1e-7
assert np.all(balanced>=mlo-1e-13) and np.all(balanced<=mhi+1e-13)
jlo=newv/mhi;jhi=newv/mlo
outside=((jlo<.95)|(jhi>1.05))
estimateJ=newv/balanced
file=out/'reference-density-envelopes.npz'
np.savez_compressed(file,nodes=x,tets=t,faces=f,classes=cls,massLower=mlo,massUpper=mhi,
                    diagnosticBalancedMass=balanced,posedVolume=newv,oldReferenceTotal=np.array(total))
record=dict(remeshSha256=digest,archiveSha256=sha(file),oldReferenceTotalMm3=total,
    originalSeamRatio=[float(j45.min()),float(j45.max())],
    newSeamRatioEnvelope=[float(jlo.min()),float(jhi.max())],
    envelopesWithinOriginalGuard=int((~outside).sum()),totalEnvelopes=len(t),
    absoluteMassRange=[float(mlo.sum()),float(mhi.sum())],
    quadratureRelativeTotalDrift=float(drift/total),
    estimatedSeamOutside=int(((estimateJ<.95)|(estimateJ>1.05)).sum()),
    rangeWidthRatioQuantiles=np.quantile(jhi-jlo,[0,.5,.9,.95,1.]).tolist(),
    candidateCountQuantiles=np.quantile(candidate_count,[0,.5,.9,.95,1.]).tolist(),
    counts=counts,localTransferCertified=False,motionCertified=False,releaseEligible=False)
print('MATERIAL_TRANSFER '+json.dumps(record,allow_nan=False),flush=True)
(out/'material-bounds.json').write_text(json.dumps(record,allow_nan=False,indent=2)+'\n')
