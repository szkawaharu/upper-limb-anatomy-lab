"""Reproduce the exact equal-total-weight joint objective, or the extended
same-source-plane nonworsening guard from the known prior D2+joint witnesses."""
import json,hashlib,sys
from pathlib import Path
G=Path(sys.argv[1])if len(sys.argv)>1 else Path('../grid0600')
R=Path(__file__).resolve().parent;P=R.parent/'20270101-0600';G.mkdir(exist_ok=True)
rows=[]
for n in ['middle-visible-guide0600','middle-crease-guide0600']:
 a=json.load(open(P/(n+'.json')))['rows'];total=sum(q['weight']for q in a)
 for q in a:rows.append(dict(q,weight=q['weight']/total,guideKind=n))
r=dict(scope='Equal total guide weight across source-related visible clavicle boundary and actually visible internal crease. Separate joint trial from exact original base; neither B nor D2 selected/adopted. All guards maintained.',candidate='middle-shoulder-gap-b0130',guideCount=len(rows),rows=rows,releaseReady=False)
b=json.dumps(r,indent=2);(G/'middle-joint-guide0630.json').write_text(b);print('joint guide SHA',hashlib.sha256(b.encode()).hexdigest())
a=json.load(open(P/'middle-visible-crease-witness0600.json'));b=json.load(open(R/'middle-crease-extra-guard-summary0630.json'))['additional'];assert not ({tuple(sorted(q['adjacentFaces']))for q in a}&{tuple(sorted(q['adjacentFaces']))for q in b})
z=json.dumps(a+b,indent=2);(G/'middle-crease-extra-guards0630.json').write_text(z);print('D3 guard SHA',hashlib.sha256(z.encode()).hexdigest())
