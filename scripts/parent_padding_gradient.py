"""Research-only derivative of the existing conservative storage padding.
No threshold, arithmetic reserve, or acceptance certificate is changed.
Derivative is piecewise analytic away from max/abs ties; true original
padding and cert must be recomputed after every candidate trial.
"""
import numpy as np

def values_grad(cur,y,tets,den,scale,world):
    T=np.asarray(tets,int);den=np.asarray(den,float);scale=float(scale);world=np.asarray(world,float)
    x0=np.asarray(cur,float)[T];x1=np.asarray(y,float)[T]
    ext=scale*np.maximum(np.abs(x0),np.abs(x1));f32=2.**-24;hcoef=16*2.**-53
    host=hcoef*(np.abs(world)+ext+1e-30)
    vec=(host+f32*(f32*(ext+host)+2.**-150)+2.**-150)/scale
    qerr=np.linalg.norm(vec,axis=2)
    qgrad=(vec/np.maximum(qerr[:,:,None],1e-300))*(hcoef+f32*f32*(1+hcoef))*np.sign(x1)*(np.abs(x1)>np.abs(x0))
    e=qerr[:,:1]+qerr[:,1:];E0=x0[:,1:]-x0[:,:1];E1=x1[:,1:]-x1[:,:1]
    n0=np.linalg.norm(E0,axis=2);n1=np.linalg.norm(E1,axis=2);m=np.maximum(n0,n1)
    a,b,c=e.T;u,v,w=m.T
    factor=(1+1e-12)/den
    pad=(a*v*w+u*b*w+u*v*c+a*b*w+a*v*c+u*b*c+a*b*c)*factor+4e-8
    pe=np.stack([(v+b)*(w+c),(u+a)*(w+c),(u+a)*(v+b)],axis=1)*factor[:,None]
    pm=np.stack([b*w+v*c+b*c,a*w+u*c+a*c,a*v+u*b+a*b],axis=1)*factor[:,None]
    G=np.empty_like(x1);G[:,0]=qgrad[:,0]*pe.sum(axis=1)[:,None];G[:,1:]=qgrad[:,1:]*pe[:,:,None]
    edge_grad=E1/np.maximum(n1[:,:,None],1e-300)*(n1>n0)[:,:,None]*pm[:,:,None]
    G[:,0]-=edge_grad.sum(axis=1);G[:,1:]+=edge_grad
    return pad,G

def _test():
    rng=np.random.default_rng(1837);N=50
    # Make random nondegenerate 4-point cells, avoid all exact max ties.
    x=rng.normal(size=(4*N,3))*20;y=x+rng.normal(size=x.shape)*.2
    T=np.arange(4*N).reshape(N,4);den=np.abs(np.linalg.det(np.stack([x[T[:,j]]-x[T[:,0]] for j in (1,2,3)],axis=2)))
    d=rng.normal(size=x.shape);p,g=values_grad(x,y,T,den,.00555,np.array([.2,.7,-.1]))
    h=1e-4;pp=values_grad(x,y+h*d,T,den,.00555,np.array([.2,.7,-.1]))[0];pm=values_grad(x,y-h*d,T,den,.00555,np.array([.2,.7,-.1]))[0]
    actual=(pp-pm)/(2*h);pred=(g*d[T]).sum((1,2))
    assert np.max(np.abs(actual-pred))<5e-17,(actual,pred)
    print('Existing storage padding analytic derivative agrees with finite differences on 50 nondegenerate cells.')
if __name__=='__main__':_test()
