"""Necessary pairwise upper Lipschitz and reference-monotonicity tests
on provisional geometric contact and immutable trunk. A violation
rejects this common ambient chart, not the anatomy itself."""
from pathlib import Path
import sys,json
sys.argv=[sys.argv[0],sys.argv[1] if len(sys.argv)>1 else '16']
s=Path('research/20270101-0200/lower-source-contact-hypothesis0200.py').read_text();exec(compile(s[:s.index('out=[]')],'base','exec'))
tr=np.vstack([X[trunk],virt]);rows=[]
for thr in [.01,.05,.1,.25,.5,1.0]:
 hyp=np.flatnonzero(abs(d)<=thr);v=X[hyp];Y=transform(v);fixed1=np.unique(j[hyp][ww[hyp]>0]);a=tr[:,None,:]-v[None,:,:];b=tr[:,None,:]-Y[None,:,:];nn=np.sum(a*a,axis=2);ratio=np.sqrt(np.sum(b*b,axis=2)/nn);mono=np.sum((b@T)*a,axis=2)/nn
 def witness(m,kind):
  i,k=np.unravel_index(np.argmax(m) if kind=='max' else np.argmin(m),m.shape);return dict(trunk=tr[i].tolist(),hypothesisSource=v[k].tolist(),hypothesisPosed=Y[k].tolist(),value=float(m[i,k]),sourceDistance=float(np.sqrt(nn[i,k])),rawId=int(hyp[k]))
 A=node[fixed0,None,:]-node[fixed1][None,:,:];B=node[fixed0,None,:]-transform(node[fixed1])[None,:,:];Nn=np.sum(A*A,axis=2);RR=np.sqrt(np.sum(B*B,axis=2)/Nn);MM=np.sum((B@T)*A,axis=2)/Nn
 r=dict(threshold=thr,points=len(v),trueTrunkPoints=len(tr),ratioGT2=int((ratio>2+1e-9).sum()),monoLT005=int((mono<.005-1e-9).sum()),ratioMax=witness(ratio,'max'),monoMin=witness(mono,'min'),nodeRatioMax=float(RR.max()),nodeMonoMin=float(MM.min()),nodeRatioViolations=int((RR>2+1e-9).sum()),nodeMonoViolations=int((MM<.005-1e-9).sum()),releaseReady=False);rows.append(r);print(thr,r['ratioGT2'],r['monoLT005'],r['ratioMax']['value'],r['monoMin']['value'],r['nodeRatioMax'],r['nodeMonoMin'])
(G/f'lower-hypothesis-pair-bound-h{h:g}0200.json').write_text(json.dumps(dict(scope=__doc__,rows=rows),indent=2))
