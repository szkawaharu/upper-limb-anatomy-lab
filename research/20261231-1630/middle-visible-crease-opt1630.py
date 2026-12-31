"""Prioritize removal of deformation-created folds on visible original
material faces. No smoothing across original source faces. Keep H2
patch coarse nodes, all actual owner equations, bone sample guards,
near mixed separation, and source ray fit. Exact independent checks
are required afterward; numerical crease objective is not a visual pass."""
from pathlib import Path
p0=Path('research/20261231-1630/middle-patch-protected-contact1630.py').read_text()
old="exec(compile(p,'middle-patch-protected-contact','exec'))"
exec(compile(p0.rsplit(old,1)[0],'patch-protected-source-prepare','exec'))
patch=r"""
s=s.replace("tag=seed+'-patchguard1630'","tag=seed+'-crease1630'")
i=s.index('def metrics(Y,grad=False):')
s=s[:i]+'''
crease=load('crease','research/20261231-1630/crease-metric1630.py')
cj,cw=g.weights(crease.X[crease.v],lo,n,h)
creaseWeight=5000.
def creaseMetric(Y,grad=False):
 Pm=np.einsum('ij,ijk->ik',cw,Y[cj])
 if grad:
  q,G=crease.loss(Pm,True)
  return q,scatter(cj,cw,G)
 return crease.loss(Pm)
'''+s[i:]
s=s.replace("+60*contactLoss","+60*contactLoss\n if grad:rCrease,G=creaseMetric(Y,True);GG+=creaseWeight/12*G\n else:rCrease=creaseMetric(Y)\n loss+=creaseWeight*rCrease['loss']")
s=s.replace("'contactProxyLoss':contactLoss,'loss':loss","'contactProxyLoss':contactLoss,'visibleCrease':rCrease,'loss':loss")
s=s.replace("and v['contactProxyLoss']<q['contactProxyLoss']-1e-8:","and v['contactProxyLoss']<=q['contactProxyLoss']+1e-8 and v['visibleCrease']['loss']<q['visibleCrease']['loss']-1e-8:")
s=s.replace("'mixed',round(v['contactProxyLoss'],3),'trust'","'mixed',round(v['contactProxyLoss'],3),'crease',round(v['visibleCrease']['loss'],4),'trust'")
s=s.replace("trust=.1","trust=.08")
"""
p=p.replace('HOOK=guard+needle','guard += '+repr(patch)+'\nHOOK=guard+needle')
exec(compile(p,'middle-visible-crease','exec'))
