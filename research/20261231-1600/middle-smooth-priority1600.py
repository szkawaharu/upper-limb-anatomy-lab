"""Soft deformation-gradient smoothness, not smoothing source geometry.
Keep original material edges, source owner point equations, near-mixed
separation guard, source ray and source-depth checks. Penalize uneven
second differences of the ambient chart on source-supported nodes only,
with contact-priority local fidelity to the verified prior field.
Research diagnostic; independent contact and visual tests required."""
from pathlib import Path
p=Path('research/20261231-1600/middle-contact-priority1600.py').read_text()
# Append an extra final source transformation before the nested hook is compiled.
needle="guard += "
# previous wrapper's final patch insertion adds to guard, after base hook.
# Add the smoothing patch in its own repr safely without nested quote edits.
extra=r"""
s=s.replace("tag=seed+'-priority1600'","tag=seed+'-smooth1600'")
k=s.index("seedP=pos(z['field'])")
s=s[:k]+'''
# Restrict second-difference regularization to physical source-supported
# grid locations rather than the entire invisible ambient box.
used=np.zeros(N,bool);used[np.unique(jj[ww>1e-12])]=True
cube=np.arange(N).reshape(tuple(n));triples=[]
for axis in range(3):
 sl=[slice(None)]*3;sl[axis]=slice(1,-1);mid=cube[tuple(sl)].ravel()
 sl[axis]=slice(0,-2);i=cube[tuple(sl)].ravel();sl[axis]=slice(2,None);j=cube[tuple(sl)].ravel()
 v=used[mid]&(used[i]|used[j]);triples.append(np.stack([i[v],mid[v],j[v]],1))
trip=np.concatenate(triples);assert len(trip)>0
smoothWeight=1000./len(trip)
print('chart smooth supported triples',len(trip),flush=True)
def smoothMetric(U,gradient=False):
 a,b,c=trip.T;d=U[a]-2*U[b]+U[c];val=float(smoothWeight*np.sum(d*d))
 r={'loss':val,'rmsSecondDiffMm':float(np.sqrt(val/1000))}
 if not gradient:return r
 G=np.zeros_like(U);q=2*smoothWeight*d
 np.add.at(G,a,q);np.add.at(G,b,-2*q);np.add.at(G,c,q)
 return r,G
'''+s[k:]
s=s.replace("loss=12*sum(x['loss']for x in rows)+.6*fl+.5*rRay['loss']+60*contactLoss","if grad:rS,G=smoothMetric(Y,True);GG+=10./12*G\n else:rS=smoothMetric(Y)\n loss=12*sum(x['loss']for x in rows)+.6*fl+.5*rRay['loss']+60*contactLoss+10*rS['loss']")
s=s.replace("'contactProxyLoss':contactLoss,'loss':loss","'contactProxyLoss':contactLoss,'chartSmooth':rS,'loss':loss")
s=s.replace("and v['contactProxyLoss']<q['contactProxyLoss']-1e-8:","and v['contactProxyLoss']<q['contactProxyLoss']-1e-8 and v['chartSmooth']['loss']<=q['chartSmooth']['loss']+1e-7:")
s=s.replace("'mixed',round(v['contactProxyLoss'],3),'trust'","'mixed',round(v['contactProxyLoss'],3),'smooth',round(v['chartSmooth']['rmsSecondDiffMm'],4),'trust'")
"""
# Modify priority wrapper at its final exec of processed near wrapper.
old="exec(compile(p,'middle-contact-priority-wrapper','exec'))"
assert old in p
p=p.replace(old,"p=p.replace('HOOK=guard+needle','guard += '+repr(EXTRA)+'\\nHOOK=guard+needle')\n"+old)
# Actually previous wrapper builds a string p of the modified near outer
# source. Apply the source patch before its final execution via global.
EXTRA=extra
# Instead of generating nested string escapes, execute prior wrapper
# up to the point where p is the processed near source, then inject.
p0=Path('research/20261231-1600/middle-contact-priority1600.py').read_text()
exec(compile(p0.rsplit(old,1)[0],'priority-source-prepare','exec'))
assert 'HOOK=guard+needle' in p
p=p.replace('HOOK=guard+needle','guard += '+repr(EXTRA)+'\nHOOK=guard+needle')
exec(compile(p,'smooth-contact-priority-wrapper','exec'))
