"""Research-only helpers for changing swept-volume extremum locations.
Candidate proposals, not acceptance: exact independent certification remains required.
"""
import numpy as np

def cubic_extrema(f, j, k, l):
    f,j,k,l=np.broadcast_arrays(*[np.asarray(x,dtype=float) for x in (f,j,k,l)])
    A=3*l;B=2*k;C=j;disc=B*B-4*A*C
    q=-.5*(B+np.where(B>=0,1.,-1.)*np.sqrt(np.maximum(disc,0.)))
    with np.errstate(divide='ignore',invalid='ignore'):
        r1=q/A;r2=C/q;linear=-C/B
    quadratic=(np.abs(A)>1e-15)&(disc>=0)
    t1=np.where(quadratic,r1,linear);t2=np.where(quadratic,r2,0.)
    t1=np.where(np.isfinite(t1)&(t1>0)&(t1<1),t1,0.);t2=np.where(np.isfinite(t2)&(t2>0)&(t2<1),t2,0.)
    ts=np.stack([np.zeros_like(f),np.ones_like(f),t1,t2]);vs=f+ts*(j+ts*(k+ts*l))
    mi=np.argmin(vs,axis=0);ma=np.argmax(vs,axis=0)
    return tuple(np.take_along_axis(a,b[None,...],axis=0)[0] for a,b in ((vs,mi),(vs,ma),(ts,mi),(ts,ma)))

def select_guards(before, after, low, high, limit=40, growth=1.2, target=0.):
    """Return newly adverse sample times including previously passing cells."""
    mn0,mx0,_,_=cubic_extrema(*before);mn,mx,tl,th=cubic_extrema(*after)
    d0=np.maximum(np.maximum(low-mn0,mx0-high),0);d=np.maximum(np.maximum(low-mn,mx-high),0)
    ids=np.argsort(d)[-limit:];return {int(i):(float(tl[i]),float(th[i])) for i in ids if d[i]>target and d[i]>growth*d0[i]}

def _test():
    # A cell whose old maximum is at t=0 can acquire a substantial interior bulge
    # while both endpoint values remain safe. Old-extremum-only rows miss it.
    old=tuple(np.array([v]) for v in [1.04,-.01,0,0]);new=tuple(np.array([v]) for v in [1.04,.08,-.08,0])
    mn,mx,tl,th=cubic_extrema(*new);assert np.allclose([mx[0],th[0]],[1.06,.5])
    g=select_guards(old,new,np.array([.95]),np.array([1.05]),target=1e-6)
    assert 0 in g and abs(g[0][1]-.5)<1e-12
    # Compare exact extrema against dense independent samples, not just endpoints.
    rng=np.random.default_rng(1652);c=rng.normal(size=(4,300));m1,m2,_,_=cubic_extrema(*c);t=np.linspace(0,1,2001)[:,None];v=c[0]+t*(c[1]+t*(c[2]+t*c[3]));assert (m1<=v.min(0)+1e-12).all() and (m2>=v.max(0)-1e-12).all()
    assert max(float((v.min(0)-m1).max()),float((m2-v.max(0)).max()))<1e-6
    # A constant path has no new guard.
    assert not select_guards(old,old,np.array([.95]),np.array([1.05]),target=0.)
    print('Moving-extremum regression + 300 cubic reference checks passed')
if __name__=='__main__':_test()
