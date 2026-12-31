"""Compare exact midpoint source-separated parent identities to the
two independently measured endpoint maps, plus optional previous same pose.
Original true owner value rechecked against actual measured rig."""
from pathlib import Path
import numpy as np,json,gzip,sys
from scipy.spatial.transform import Rotation
D=Path('../grid1400');G=Path('../grid0030');S=.00555;tag=sys.argv[1];prev=sys.argv[2]if len(sys.argv)>2 else None;ends=['direct-broad-normal0000','direct-neighbor-postant-guard0000'];z=np.load(D/(tag+'.npz'));b=np.load(D/(ends[0]+'.npz'));assert all(np.array_equal(z[k],b[k])for k in ['lo','n','step','pinScapula','pinHumerus'])
p=json.load(open('/tmp/stock-midpoint0030/receipt.json'));rig=next(x['meta']['bones']for x in p['poses']if x['angle']==134.75);X=np.indices(tuple(z['n'])).reshape(3,-1).T*float(z['step'])+z['lo']
for k,pin in [('scapula','pinScapula'),('humerus','pinHumerus')]:
 ix=z[pin];q=rig[k];a=Rotation.from_quat(q['q']).apply(X[ix]-np.array(q['rest'])/S)+np.array(q['p'])/S;assert np.array_equal(z['field'][ix],a)
def load(t):
 P=D/(t+'-parts');r=json.load(open(P/'contact-receipt2030.json'));d={}
 for q in r['rows']:
  key=(q['A'],q['B']);d[key]={(w['parentA'],w['parentB'])for w in json.load(gzip.open(P/(key[0]+'--'+key[1]+'-ledger.json.gz')))['witnesses']}
 return r,d
ra,a=load(ends[0]);rb,b=load(ends[1]);rc,c=load(tag);rp,p=(load(prev)if prev else (None,None));rows=[]
for k in c:
 A,B,C=a[k],b[k],c[k];U=A|B;I=A&B
 if A or B or C:
  row=dict(A=k[0],B=k[1],at135=len(A),at134p5=len(B),atMid=len(C),inBoth=len(I),novelVsUnion=len(C-U),lostVsBoth=len(I-C),novelPairs=sorted(C-U),lostBothPairs=sorted(I-C),newVs135=len(C-A),newVs134p5=len(C-B))
  if p is not None:row.update(previous=len(p[k]),addedVsPrev=len(C-p[k]),removedVsPrev=len(p[k]-C),addedPrevPairs=sorted(C-p[k]),removedPrevPairs=sorted(p[k]-C))
  rows.append(row)
out=dict(scope=__doc__,candidate=tag,previous=prev,at135External=ra['externalNew'],at134p5External=rb['externalNew'],currentExternal=rc['externalNew'],currentInternal=rc['internalNew'],currentUnresolved=rc['unresolved'],novelVsUnion=sum(x['novelVsUnion']for x in rows),lostVsBoth=sum(x['lostVsBoth']for x in rows),rows=rows,releaseReady=False,ownerExact=True)
if prev:out.update(priorExternal=rp['externalNew'],addedVsPrev=sum(x['addedVsPrev']for x in rows),removedVsPrev=sum(x['removedVsPrev']for x in rows))
(G/(tag+'-pairdiff0030.json')).write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='rows'});print([{k:v for k,v in r.items()if 'Pairs'not in k}for r in rows])
