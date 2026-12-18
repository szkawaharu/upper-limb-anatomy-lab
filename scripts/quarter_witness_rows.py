"""Analytic control gradient for a swept tet, proposal-only; cert is unchanged."""
import numpy as np

def gradients(x,z,T,den,t):
    t=np.asarray(t)[:,None]
    d=z[T]-x[T]; p=x[T]+t[:,:,None]*d
    a,b,c=(p[:,j]-p[:,0] for j in (1,2,3))
    da,db,dc=(d[:,j]-d[:,0] for j in (1,2,3))
    U,V,W=np.cross(b,c),np.cross(c,a),np.cross(a,b)
    Ud=np.cross(db,c)+np.cross(b,dc)
    Vd=np.cross(dc,a)+np.cross(c,da)
    Wd=np.cross(da,b)+np.cross(a,db)
    G=np.stack([-U-V-W,U,V,W],1)/den[:,None,None]
    D=np.stack([-Ud-Vd-Wd,Ud,Vd,Wd],1)/den[:,None,None]
    return G,D

def controls_grad(x,z,T,den,a,b,c):
    g0,d0=gradients(x,z,T,den,a);g1,d1=gradients(x,z,T,den,b)
    a=a[:,None,None];b=b[:,None,None];h=(b-a)/3;c=c[:,None,None]
    L0=(1-a)*g0;L1=(1-b)*g1;R0=a*g0;R1=b*g1
    Ld0=(1-a)*d0-g0;Ld1=(1-b)*d1-g1
    Rd0=a*d0+g0;Rd1=b*d1+g1
    L=np.where(c==0,L0,np.where(c==1,L0+h*Ld0,np.where(c==2,L1-h*Ld1,L1)))
    R=np.where(c==0,R0,np.where(c==1,R0+h*Rd0,np.where(c==2,R1-h*Rd1,R1)))
    return L,R

if __name__=='__main__':
    rng=np.random.default_rng(1904);N=250;T=np.arange(N*4).reshape(N,4)
    x=rng.normal(size=(N*4,3));z=x+.1*rng.normal(size=x.shape)
    den=np.ones(N);a=rng.uniform(0,.8,N);b=a+rng.uniform(0,.2,N);c=rng.integers(0,4,N)
    L,R=controls_grad(x,z,T,den,a,b,c)
    def cubic_controls_from_samples(p0,p1,p2,p3):
        return np.stack([p0,(18*p1-9*p2-5*p0+2*p3)/6,
                         (18*p2-9*p1+2*p0-5*p3)/6,p3])
    def val(x,z,t):
        p=x[T]+t[:,None,None]*(z[T]-x[T])
        return np.linalg.det(p[:,1:]-p[:,:1])
    def q(x,z):
        v=cubic_controls_from_samples(*(val(x,z,a+i*(b-a)/3) for i in range(4)))
        return v[c,np.arange(N)]
    dx=rng.normal(size=x.shape);dz=rng.normal(size=z.shape);h=1e-5
    pred=(L*dx[T]+R*dz[T]).sum((1,2))
    actual=(q(x+h*dx,z+h*dz)-q(x-h*dx,z-h*dz))/(2*h)
    np.testing.assert_allclose(pred,actual,rtol=1e-6,atol=2e-8);print('250 analytic Bernstein control gradients passed finite difference regression')
