"""Conservative local-J bounds for linear interpolation of tetrahedral nodes.
The determinant is cubic; Bernstein controls bound it over each subinterval.
Unresolved intervals are rejected, not interpreted as proven violations.
Floating-point numerical guard, not exact arithmetic or nonlinear motion.
"""
import numpy as np

def controls(F,G):
    def det(a,b,c):
        return np.einsum('ij,ij->i',a,np.cross(b,c))
    a,b,c=F.transpose(2,0,1);d,e,f=G.transpose(2,0,1)
    return np.stack([det(a,b,c),
        (det(d,b,c)+det(a,e,c)+det(a,b,f))/3,
        (det(a,e,f)+det(d,b,f)+det(d,e,c))/3,
        det(d,e,f)],axis=1)

def certify(F,G,lower=.95,upper=1.05,max_depth=12):
    assert F.shape==G.shape and F.ndim==3 and F.shape[1:]==(3,3)
    assert np.isfinite(F).all() and np.isfinite(G).all()
    c=controls(F,G);fail=set();tested=0;deepest=0;lo=np.inf;hi=-np.inf
    def visit(ids,p,depth):
        nonlocal tested,deepest,lo,hi
        if not len(ids):return
        keep=np.array([int(i) not in fail for i in ids]);ids=ids[keep];p=p[keep]
        if not len(ids):return
        tested+=len(ids);deepest=max(deepest,depth)
        minimum=p.min(1);maximum=p.max(1)
        ok=(minimum>=lower+1e-10)&(maximum<=upper-1e-10)
        if ok.any():
            lo=min(lo,float(minimum[ok].min()));hi=max(hi,float(maximum[ok].max()))
        ids=ids[~ok];p=p[~ok]
        if not len(ids):return
        mid1=(p[:,:-1]+p[:,1:])*.5;mid2=(mid1[:,:-1]+mid1[:,1:])*.5
        mid=(mid2[:,0]+mid2[:,1])*.5
        bad=(p[:,0]<lower)|(p[:,0]>upper)|(p[:,3]<lower)|(p[:,3]>upper)|(mid<lower)|(mid>upper)
        if depth>=max_depth:bad[:]=True
        fail.update(map(int,ids[bad]))
        k=~bad
        left=np.stack([p[:,0],mid1[:,0],mid2[:,0],mid],axis=1)
        right=np.stack([mid,mid2[:,1],mid1[:,2],p[:,3]],axis=1)
        visit(ids[k],left[k],depth+1);visit(ids[k],right[k],depth+1)
    visit(np.arange(len(F)),c,0)
    return dict(elements=len(F),unresolvedCount=len(fail),unresolvedIds=sorted(fail),
                certifiedBounds=[float(lo),float(hi)] if np.isfinite(lo) else None,
                intervalTests=tested,maxDepth=deepest,allElementsWithinGuard=not fail,
                numericalMargin=1e-10,exactArithmeticCertified=False)

def synthetic():
    I=np.eye(3)[None]
    assert certify(I,I)['allElementsWithinGuard']
    # Positive unit-volume endpoints, collapsed midpoint.
    R=np.diag([-1.,-1.,1.])[None]
    assert not certify(I,R)['allElementsWithinGuard']
    # Det remains 1 under an affine shear.
    S=I.copy();S[0,0,1]=2.
    assert certify(I,S)['allElementsWithinGuard']
    rng=np.random.default_rng(77);A=rng.normal(size=(32,3,3));B=rng.normal(size=A.shape)
    p=controls(A,B)
    for t in (.13,.5,.89):
        b=np.array([(1-t)**3,3*t*(1-t)**2,3*t*t*(1-t),t**3])
        assert np.allclose(p@b,np.linalg.det((1-t)*A+t*B),atol=1e-12)
if __name__=='__main__':
    synthetic()
    print('PASS continuous cubic J: hidden midpoint collapse, affine shear, independent determinant')
