"""Alternative soft target using EXISTING continuous stock rhomboid
weights and measured scapula rigid transform; no endpoint changes or
new anchors. The raw stock-lift guide has 18.99 mm RMS discrepancy
relative to this same-weight source reference. Keep both separate,
and preserve shared middle exact supports while fitting the alternative."""
from pathlib import Path
s=Path('research/20261231-1700/major-shared-sparse1700.py').read_text()
s=s.replace("tag='major-shared-sparse-a105-h4-1700'","tag='major-weight-shared-a105-h4-1700'")
s=s.replace("guide=X+q[par]-c[par]","""from scipy.spatial.transform import Rotation
rig=pose['meta']['bones']['scapula'];rot=Rotation.from_quat(rig['q']);tx=lambda a:rot.apply(a-np.asarray(rig['rest'])/S)+np.asarray(rig['p'])/S
stockGuide=X+q[par]-c[par];guide=X+(tx(X)-X)*w[par,None];q=c+(tx(c)-c)*w[:,None];print('same-weight vs stock raw RMS',np.sqrt(np.mean(np.sum((guide-stockGuide)**2,axis=1))),flush=True)""")
# Re-anchor graph regularizer to an analytic same-weight spatial guide
# obtained via scalar regularization; weights remain soft original controls.
i=s.index("history=[];best=None");s=s[:i]+"""
Lw=W.T@diags(mass)@W+Wc.T@Wc*(200/len(c));bw=W.T@(mass*w[par])+Wc.T@w*(200/len(c));A=K+.5*Lw+diags(np.full(N,mu));M=diags(1/A.diagonal());Wnode,info=cg(A,.5*bw+mu*.33,x0=np.full(N,.33),M=M,rtol=1e-8,maxiter=1400);assert info==0;assert np.isfinite(Wnode).all();Wnode=np.clip(Wnode,float(w.min()),float(w.max()));ref=node+(tx(node)-node)*Wnode[:,None]
"""+s[i:]
s=s.replace("b=K@base+weight*rhs+mu*base","b=K@ref+weight*rhs+mu*ref").replace("for weight in [.002,.01,.05,.2,1.,5.]","for weight in [.01,.05,.2,1.,5.]")
s=s.replace("sourceWeightsSHA=f['weights']['sha'],history=history","sourceWeightsSHA=f['weights']['sha'],target='same original stock weights applied to measured scapula transform; separate research guide',history=history")
exec(compile(s,'major-weight-guide','exec'))
