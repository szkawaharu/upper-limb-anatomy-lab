"""Non-release volume sensitivity at 85, 87.5, and 90 degrees.

Extract GH Actions artifacts 16710144420 and 16692733359 into the
working directory; run with OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1.
No geometry is exported. Contact and continuous motion are not checked.
The five reported counts are estimated, definite, conservative envelope,
definite in the shoulder quartile, and inverted. Units are model mm.
"""
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.sparse import coo_matrix, eye, kron, vstack
from scipy.sparse.linalg import lsmr

for name, digest in {
    "diagnostic-passage.npz": "633c365b893f3de896a7d9419f7598e9a712b4e0c0f1866d88277a9f4cd5c628",
    "reference-density-envelopes.npz": "7acf23934c799b9ea2fcfe8928328d33289f0aaca31b09a20ed40fdb2c7e99c2",
}.items():
    if hashlib.sha256(Path(name).read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected pinned fixture: {name}")

p = np.load("diagnostic-passage.npz", allow_pickle=False)
a = np.load("reference-density-envelopes.npz", allow_pickle=False)
t, f, mass, low, high = [a[k] for k in ("tets","faces","diagnosticBalancedMass","massLower","massUpper")]
assert np.array_equal(p["faces"],f)
pins = a["classes"] >= 0
ring = np.unique(f[[41314,41329]])
protected = np.any(np.isin(f,ring),axis=1)
locked = pins | np.isin(np.arange(len(pins)),np.unique(f[protected]))
skin = np.isin(np.arange(len(pins)),f.ravel())
q = a["nodes"][t,0].mean(1)
shoulder = q >= np.quantile(q,.75)
edge = np.unique(np.sort(np.concatenate((f[:,[0,1]],f[:,[1,2]],f[:,[2,0]])),axis=1),axis=0)
I = np.eye(3)
def volume_grad(x):
    A,B,C = np.moveaxis(x[t[:,1:]]-x[t[:,:1]],1,0)
    gg = np.stack((np.cross(B,C),np.cross(C,A),np.cross(A,B)),axis=1)/6
    return (A*gg[:,0]).sum(1),np.concatenate((-gg.sum(1,keepdims=True),gg),axis=1)
def report(v):
    est = (v < .95*mass)|(v > 1.05*mass)
    certain = (v < .95*low)|(v > 1.05*high)
    robust = (v < .95*high)|(v > 1.05*low)
    return [int(est.sum()),int(certain.sum()),int(robust.sum()),int((shoulder&certain).sum()),int((v<=0).sum())]
def stretches(x,restore):
    D=x[f[:,1:]]-x[f[:,:1]]
    sig=np.linalg.svd(restore@D,compute_uv=False)
    return int(((sig[:,0]>4)|(sig[:,1]<.25)).sum())
D=a["nodes"][f[:,1:]]-a["nodes"][f[:,:1]]
restore=np.linalg.inv(np.linalg.cholesky(D@D.transpose(0,2,1)))
rows=np.broadcast_to(np.arange(len(t))[:,None,None],(len(t),4,3))
cols=3*t[:,:,None]+np.arange(3)
reg=coo_matrix((np.tile([1.,-1.],len(edge)),(np.repeat(np.arange(len(edge)),2),edge.ravel())),shape=(len(edge),len(pins))).tocsr()
reg = kron(reg,eye(3)).tocsr()
for angle in (85.,87.5,90.):
    x0 = p["nodes"][np.flatnonzero(p["angles"]==angle).item()].astype(float)
    raw,g0 = volume_grad(x0)
    assert np.all(raw>0)
    bare = skin[t].all(1)
    certain=(raw<.95*low)|(raw>1.05*high)
    print(json.dumps(dict(angle=angle,initial=report(raw),true_fixed=int((certain&pins[t].all(1)).sum()),
      protected_fixed=int((certain&locked[t].all(1)).sum()),all_skin=int((certain&bare).sum()))),flush=True)
    nrm = np.zeros_like(x0)
    D = x0[f[:,1:]]-x0[f[:,:1]]
    fn=np.cross(D[:,0],D[:,1])
    np.add.at(nrm,f.ravel(),np.repeat(fn,3,axis=0))
    nrm/=np.maximum(np.linalg.norm(nrm,axis=1,keepdims=True),1e-20)
    P = nrm[:,:,None]*nrm[:,None,:]
    for mode in ("interior","tangent","full"):
        x=x0.copy()
        Q=np.broadcast_to(I,(len(x),3,3)).copy()
        if mode=="interior": Q[skin]=0
        if mode=="tangent": Q[skin]-=P[skin]
        Q[locked]=0
        w=np.sqrt(np.where(shoulder,2.,1.)*np.clip(np.sqrt(mass/np.median(mass)),.3,4.))
        def cost(v):
            r=v/mass
            return np.linalg.norm(w*(r-np.clip(r,.96,1.04)))**2
        for iteration in range(4):
            v,g=volume_grad(x)
            r=v/mass
            J=coo_matrix(((w[:,None,None]*(g[:, :, None,:]@Q[t]).squeeze(2)/mass[:,None,None]).ravel(),(rows.ravel(),cols.ravel())),shape=(len(t),x.size)).tocsr()
            active=(r<.96)|(r>1.04)
            S=vstack([J[active],.09*J[~active],5.0*reg,2.0*eye(x.size)]).tocsr()
            target=np.r_[w[active]*(np.clip(r[active],.96,1.04)-r[active]),np.zeros((~active).sum()+len(edge)*3+x.size)]
            step=(Q@lsmr(S,target,maxiter=32,atol=1e-5,btol=1e-5)[0].reshape(-1,3,1)).squeeze(2)
            norm=np.linalg.norm(step,axis=1)
            step*=np.minimum(1.,np.where(skin,.05,.12)/np.maximum(norm,1e-20))[:,None]
            accepted=False
            for scale in (1.,.5,.25,.125):
                y=x+scale*step
                z=y-x0; length=np.linalg.norm(z,axis=1)
                y=x0+z*np.minimum(1.,np.where(skin,.13,.32)/np.maximum(length,1e-20))[:,None]
                yy=y.astype('f4').astype(float)
                vn,_=volume_grad(yy)
                if np.all(vn>0) and cost(vn)<cost(v) and stretches(yy,restore)<=stretches(x0,restore):
                    x=yy; accepted=True; break
            if not accepted: break
        v,_=volume_grad(x)
        assert np.array_equal(x[locked],x0[locked])
        print(json.dumps(dict(angle=angle,mode=mode,result=report(v),
          cost=cost(v),normal=max(abs((nrm[skin]*(x-x0)[skin]).sum(1))),
          surface=float(np.max(np.linalg.norm((x-x0)[skin],axis=1))),stretch=stretches(x,restore))),flush=True)
