"""Compare exact contact-parent sets and attachment invariants vs accepted
research baseline (not public release). No new contacts can be waived."""
from pathlib import Path
import json,gzip,sys,numpy as np
D=Path('../grid1400');G=Path('../grid0000');base,candidate=sys.argv[1:3]
a=np.load(D/(base+'.npz'));b=np.load(D/(candidate+'.npz'));assert all(np.array_equal(a[k],b[k])for k in ['lo','n','step','pinScapula','pinHumerus'])
own=np.union1d(a['pinScapula'],a['pinHumerus'])
neighbor='neighbor134p5' in candidate
if neighbor:
 from scipy.spatial.transform import Rotation
 S=.00555;rig=json.load(open('/tmp/stock-neighbor0000/receipt.json'));rig=next(x['meta']['bones']for x in rig['poses']if x['angle']==134.5)
 X=np.indices(tuple(b['n'])).reshape(3,-1).T*float(b['step'])+b['lo']
 for k,pin in [('scapula','pinScapula'),('humerus','pinHumerus')]:
  q=rig[k];ix=b[pin];wanted=Rotation.from_quat(q['q']).apply(X[ix]-np.array(q['rest'])/S)+np.array(q['p'])/S
  assert np.array_equal(b['field'][ix],wanted)
else:
 assert np.array_equal(a['referenceRotation'],b['referenceRotation']) and np.array_equal(a['field'][own],b['field'][own])
z=b['field']-a['field'];d=dict(ownerExact=True,neighborPose=neighbor,ownerNodes=len(own),changedNodes=int((z!=0).any(1).sum()),maxNodeDeltaMm=float(np.linalg.norm(z,axis=1).max()))
a=D/(base+'-parts');b=D/(candidate+'-parts');ra=json.load(open(a/'contact-receipt2030.json'));rb=json.load(open(b/'contact-receipt2030.json'));rows=[]
for q in rb['rows']:
 k,l=q['A'],q['B'];p=f'{k}--{l}-ledger.json.gz'
 def ids(x):return {(w['parentA'],w['parentB'])for w in json.load(gzip.open(x/p))['witnesses']}
 x,y=ids(a),ids(b)
 if x or y:rows.append(dict(A=k,B=l,prior=len(x),now=len(y),lost=len(x-y),added=len(y-x),addedPairs=sorted(y-x),removedPairs=sorted(x-y)))
out=dict(base=base,candidate=candidate,priorInternal=ra['internalNew'],priorExternal=ra['externalNew'],currentInternal=rb['internalNew'],currentExternal=rb['externalNew'],currentUnresolved=rb['unresolved'],added=sum(x['added']for x in rows),removed=sum(x['lost']for x in rows),rows=rows,releaseReady=False,**d);print(out);(G/(candidate+'-pairdiff0000.json')).write_text(json.dumps(out,indent=2))
