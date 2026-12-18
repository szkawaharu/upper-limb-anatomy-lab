"""Exact preliminary certificate witness diagnostics; proposal-only.
The original certificate remains separately authoritative."""
import numpy as np

def witnesses(f,j,k,l,lo,hi,depth=12):
    """Return low/high violations and winning control time/type per cell.
    Controls are evaluated by exactly the same recursive de Casteljau
    subdivision as the existing preliminary gate. Only failing intervals
    are subdivided. A leaf is a witness, not an independent certificate."""
    n=len(f)
    low=np.zeros(n); high=np.zeros(n)
    lowa=np.zeros(n); higha=np.zeros(n)
    lowb=np.zeros(n); highb=np.zeros(n)
    lowc=np.zeros(n,np.int8); highc=np.zeros(n,np.int8)
    Q=np.stack([f,f+j/3,f+(2*j+k)/3,f+j+k+l])
    todo=[(0,0.,1.,np.arange(n),Q)]
    while todo:
        d,a,b,ids,q=todo.pop()
        li=np.argmin(q,axis=0); hi0=np.argmax(q,axis=0)
        ix=np.arange(len(ids))
        dl=np.maximum(lo[ids]-q[li,ix],0); dh=np.maximum(q[hi0,ix]-hi[ids],0)
        bad=(dl>0)|(dh>0)
        if not bad.any():continue
        if d==depth:
            z=dl>low[ids]; ii=ids[z]
            low[ii]=dl[z];lowa[ii]=a;lowb[ii]=b;lowc[ii]=li[z]
            z=dh>high[ids];ii=ids[z]
            high[ii]=dh[z];higha[ii]=a;highb[ii]=b;highc[ii]=hi0[z]
            continue
        ids=ids[bad];p,q0,r,s=q[:,bad];u=(p+q0)/2;v=(q0+r)/2;w=(r+s)/2;z=(u+v)/2;y=(v+w)/2;m=(z+y)/2;tm=(a+b)/2
        todo.append((d+1,a,tm,ids,np.stack([p,u,z,m])))
        todo.append((d+1,tm,b,ids,np.stack([m,y,w,s])))
    return low,high,lowa,lowb,lowc,higha,highb,highc


def cubic_controls_from_samples(p0,p1,p2,p3):
    """Convert four equally spaced cubic samples to Bernstein controls.
    Linear for values or derivatives. Useful for witness proposal rows."""
    return np.stack([p0,(18*p1-9*p2-5*p0+2*p3)/6,
                     (18*p2-9*p1+2*p0-5*p3)/6,p3])

def _test():
    f=np.array([1.,1.,1.]);j=np.array([-.4,0.,.4]);k=np.array([.4,0.,-.4]);l=np.zeros(3)
    v=witnesses(f,j,k,l,np.full(3,.95),np.full(3,1.05))
    assert np.isclose(v[0][0],.05) and np.isclose(v[1][2],.05)
    assert v[0][1]==0 and v[1][1]==0
    rng=np.random.default_rng(1734);c=rng.normal(size=(4,300))
    for a,b in [(0.,1.),(.2,.7),(.232177734375,.232421875)]:
        h=b-a
        def p(t):return c[0]+t*(c[1]+t*(c[2]+t*c[3]))
        def d(t):return c[1]+t*(2*c[2]+t*3*c[3])
        g=cubic_controls_from_samples(p(a),p(a+h/3),p(a+2*h/3),p(b))
        exact=np.stack([p(a),p(a)+h*d(a)/3,p(b)-h*d(b)/3,p(b)])
        np.testing.assert_allclose(g,exact,atol=6e-15,rtol=1e-13)
    # The adaptive subdivision agrees with exhaustive dyadic leaf controls
    # on random cubics, for the same bounds and depth.
    f,j,k,l=c;lo=np.full(300,-.5);hi=np.full(300,1.5);depth=5
    w=witnesses(f,j,k,l,lo,hi,depth)
    rawlo=np.zeros(300);rawhi=np.zeros(300)
    for a in np.arange(2**depth)/2**depth:
        b=a+1/(2**depth);h=b-a
        p=lambda t:f+t*(j+t*(k+t*l));d=lambda t:j+t*(2*k+t*3*l)
        q=np.stack([p(a),p(a)+h*d(a)/3,p(b)-h*d(b)/3,p(b)])
        rawlo=np.maximum(rawlo,lo-q.min(0));rawhi=np.maximum(rawhi,q.max(0)-hi)
    np.testing.assert_allclose(w[0],rawlo,rtol=1e-12,atol=1e-14)
    np.testing.assert_allclose(w[1],rawhi,rtol=1e-12,atol=1e-14)
    print('Bernstein witness + 300 cubic conversion and exhaustive leaf tests passed')
if __name__=='__main__':_test()
