"""Exact-source guard validation: detect an endpoint-positive cubic that crosses zero,
check actual prior three-source candidates, and run a small fixed-pin descent that
cannot pass through material inversion. Nonclinical numerical diagnostic.
"""
from pathlib import Path as P
import numpy as np,json,hashlib
from determinant_guard0930 import determinant_coefficients,positive_segment,optimize_guarded,max_step,EPS
R=P('research');out=P('test-results/v077-determinant-guard-0930');out.mkdir(parents=True,exist_ok=True)
I=np.eye(3)[None,:,:];cases=[]
for label,B in [('double-root',np.diag([-2.,-2.,0.])[None,:,:]),('two-crossings',np.diag([-3.,-1.5,0.])[None,:,:]),('uniform-small',np.diag([.1,-.1,.2])[None,:,:])]:
 c=determinant_coefficients(I,B);safe=positive_segment(c,1.);a,n=max_step(c);j=np.linalg.det(I+a*B)
 if label=='uniform-small':assert safe and a==1.
 else:assert not safe and 0<a<.5 and (j>EPS).all()
 cases.append({'name':label,'coeff':c.tolist(),'fullSafe':bool(safe),'certifiedAlpha':a,'checks':n,'endpointDet':np.linalg.det(I+B).tolist(),'acceptedEndDet':j.tolist()})
rng=np.random.default_rng(74);A=rng.normal(size=(300,3,3));flip=np.linalg.det(A)<0;A[flip,:,0]*=-1;B=rng.normal(size=A.shape)*.7
c=determinant_coefficients(A,B);err=max(float(np.max(abs(np.linalg.det(A+t*B)-np.polynomial.polynomial.polyval(t,c.T))))for t in np.linspace(0,1,11));assert err<1e-10
accepted,n=max_step(c);assert accepted>0 and positive_segment(c,accepted);mn=min(float(np.linalg.det(A+t*B).min())for t in np.linspace(0,accepted,101));assert mn>EPS
randomCheck={'count':len(A),'maxPolynomialError':err,'acceptedAlpha':accepted,'sampledMin':mn,'checks':n}
base=np.array([[0.,0,0],[1.,0,0],[0.,1,0],[0.,0,1.]]);free=np.array([1]);pre=np.ones(1);goal=base.copy();goal[1,0]=-1.
def deform0(X):return np.stack([X[1]-X[0],X[2]-X[0],X[3]-X[0]],axis=1)[None,:,:]
def fun0(u):
 X=base.copy();X[free]+=u.reshape(-1,3);delta=X-goal;return float((delta*delta).sum()),(2*delta[free]).ravel()
res=optimize_guarded(fun0,base,free,pre,deform0,maxiter=30);Q=base.copy();Q[free]+=res.x.reshape(-1,3);assert np.array_equal(Q[[0,2,3]],base[[0,2,3]]) and np.linalg.det(deform0(Q)).min()>EPS and res.nit>0 and res.fun<fun0(np.zeros(3))[0]
toy={'iter':res.nit,'finalDet':float(np.linalg.det(deform0(Q))[0]),'minAcceptedDet':res.minAcceptedDet,'checks':res.certificateChecks,'termination':res.message,'finalEnergy':res.fun}
# Actual exact source and dual materials from previous checked original source.
src=(R/'coupled_three0830.py').read_text();exec(compile(src[:src.index("p=fr['meta']['bones']")],'exact three-source materials','exec'))
# Restore diagnostic output folder because previous exact-input prefix has its own output variable.
out=P('test-results/v077-determinant-guard-0930');out.mkdir(parents=True,exist_ok=True)
A0=deform(W);assert np.linalg.det(A0).min()>EPS
actual=[]
for label,folder in [('prior-positive-fields','/tmp/three0830'),('near-contact-rejected','/tmp/al0900')]:
 C=P(folder);rec=json.load(open(C/'receipt.json'));p=C/'coupled-nodes.npz';assert H(p.read_bytes())==rec['nodesSHA'];z=np.load(p);assert np.array_equal(z['elements'],E);X=z['nodesMm'];assert X.shape==W.shape
 B=deform(X-W);coeff=determinant_coefficients(A0,B);exact=np.linalg.det(deform(X));err=float(np.max(abs(exact-coeff.sum(1))));assert err<1e-7
 safe=positive_segment(coeff,1.);alpha,n=max_step(coeff);assert alpha>0 and positive_segment(coeff,alpha);end=np.linalg.det(deform(W+alpha*(X-W)));assert end.min()>EPS
 sampleMin=min(float(np.linalg.det(deform(W+t*(X-W))).min())for t in np.linspace(0,alpha,9));assert sampleMin>EPS
 if label=='near-contact-rejected':assert not safe and int((exact<=0).sum())==1
 r={'label':label,'materials':len(E),'sourceMinDet':float(np.linalg.det(A0).min()),'candidateMinDet':float(exact.min()),'candidateNonpositive':int((exact<=0).sum()),'fullSegmentCertified':bool(safe),'acceptedAlpha':alpha,'acceptedEndMin':float(end.min()),'sampledMin':sampleMin,'maxPolynomialEndpointError':err,'checks':n};actual.append(r);print('GUARD_ACTUAL',json.dumps(r),flush=True)
report={'scope':'Conservative positive-det certificate for straight static numerical step only; no candidate accepted','synthetic':cases,'random':randomCheck,'fixedPinToy':toy,'actual':actual,'releaseReady':False};(out/'receipt.json').write_text(json.dumps(report,indent=2));print('GUARD_PROOF',json.dumps(report),flush=True)
