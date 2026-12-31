"""Compare exact source-parent contact identity and owner-preserving guide progress, not just counts."""
from pathlib import Path
import json,gzip,sys,numpy as np
D=Path('../grid1400');G=Path('../grid2200');base='mid-contact-alpha-polish2130-5';candidate=sys.argv[1] if len(sys.argv)>1 else 'ray-guide-fit-large2200-common-unaccepted-localpolish2100'
a=np.load(D/(base+'.npz'));z=np.load(D/(candidate+'.npz'))
s=Path('research/20261231-1000/component-grid1000.py').read_text();exec(s[s.index('def weights('):s.index('def locks(')])
own=np.union1d(a['pinScapula'],a['pinHumerus']);post=a['posteriorFrozenNodes'];fixed=np.union1d(own,np.setdiff1d(post,z['locallyReleasedPosteriorNodes']))
d=z['field']-a['field'];r=[q for q in json.load(open(G/'ray-safe-guide10mm2200.json'))['rows']if q['safeAlpha']>.1]
X=np.array([q['source']for q in r]);target=np.array([q['safeDelta']for q in r]);j,w=weights(X,a['lo'],a['n'],float(a['step']));out=np.einsum('ij,ijk->ik',w,d[j]);score=float(np.sum(out*target)/np.sum(target*target))
q=dict(ownerExact=bool(np.array_equal(a['field'][own],z['field'][own])),frozenRemainingExact=bool(np.array_equal(a['field'][fixed],z['field'][fixed])),ownerNodes=len(own),frozenNodes=len(fixed),changedPostNodes=int(np.sum((d[post]!=0).any(1))),maxNodeDisplacementMm=float(np.linalg.norm(d,axis=1).max()),guideProgress=score,releaseReady=False)
print(q);(G/(candidate+'-guide-comparison.json')).write_text(json.dumps(q,indent=2))
a=D/(base+'-parts');b=D/(candidate+'-parts')
ra=json.load(open(a/'contact-receipt2030.json'));rb=json.load(open(b/'contact-receipt2030.json'));rows=[]
for q in rb['rows']:
 k,l=q['A'],q['B'];p=f'{k}--{l}-ledger.json.gz'
 def ids(x):return {(w['parentA'],w['parentB'])for w in json.load(gzip.open(x/p))['witnesses']}
 x,y=ids(a),ids(b)
 if x or y:rows.append(dict(A=k,B=l,prior=len(x),now=len(y),lost=len(x-y),added=len(y-x),addedPairs=sorted(y-x),removedPairs=sorted(x-y)))
out=dict(priorInternal=ra['internalNew'],priorExternal=ra['externalNew'],currentInternal=rb['internalNew'],currentExternal=rb['externalNew'],currentUnresolved=rb['unresolved'],added=sum(x['added']for x in rows),removed=sum(x['lost']for x in rows),rows=rows,releaseReady=False)
print({k:v for k,v in out.items()if k!='rows'});print([{k:v for k,v in r.items()if 'Pairs'not in k}for r in rows]);(G/(candidate+'-pairdiff.json')).write_text(json.dumps(out,indent=2))
