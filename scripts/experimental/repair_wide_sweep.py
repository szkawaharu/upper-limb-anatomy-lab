"""Minimal free-vertex correction of two identified continuous-volume failures."""
import numpy as np
from linear_volume_band import certify

def repair_wide_sweep(nodes, tets, inv, free, max_displacement=.001):
    X=nodes.copy()
    as32=lambda x:x.astype('f4').astype(float)
    result=[]
    for i,e,target in [(1,36026,.95030),(7,77587,1.04970)]:
        # J is affine in each single vertex with the other vertices fixed.
        # Move a free vertex at either end or at both ends; the unchanged
        # endpoints and adjacent spans must still pass on stored coordinates.
        tet=tets[e]
        assert set(tet).issubset(set(free))
        best=None
        for node in tet:
            q,=np.flatnonzero(tet==node)
            ids=np.flatnonzero(np.any(tets==node,axis=1))
            def measured(p):
                return float(np.linalg.det((p[1:]-p[:1]).T@inv[e]))
            def maps(p):
                p=as32(p)[tets[ids]]
                return (p[:,1:]-p[:,:1]).transpose(0,2,1)@inv[ids]
            for steps in [(i,),(i+1,),(i,i+1)]:
                A={k:X[k].copy() for k in steps}
                for k,p in A.items():
                    y=p[tet].copy(); initial=measured(y)
                    g=[]
                    for a in range(3):
                        b=y.copy();b[q,a]+=1
                        g.append(measured(b)-initial)
                    g=np.asarray(g)
                    p[node]+=(target-initial)*g/(g@g)
                sizes=[float(np.linalg.norm(p[node]-X[k,node])) for k,p in A.items()]
                if max(sizes)>max_displacement:continue
                spans=sorted(set(s for k in steps for s in (k-1,k)))
                if not all(certify(maps(A.get(s,X[s])),maps(A.get(s+1,X[s+1])))['allElementsWithinGuard'] for s in spans):
                    continue
                key=(len(steps),sum(sizes),int(node))
                if best is None or key<best[0]:
                    best=(key,A,spans,sizes)
        if best is None:raise ValueError(f'No bounded repair for span {i} tet {e}')
        key,A,spans,sizes=best
        for k,p in A.items(): X[k]=p
        result.append(dict(tet=e,node=key[-1],frames=sorted(A),spans=spans,movementsMm=sizes))
    return X,result
