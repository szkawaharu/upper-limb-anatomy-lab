"""Exact sample parent contacts compared with both adjacent corrected
anchor maps. Novel vs union is not a full contact pass."""
from pathlib import Path
import json,gzip,sys,numpy as np
D=Path('../grid1400');G=Path('../grid0030');tag=sys.argv[1];angle=float(sys.argv[2]);S=.00555
ends=['direct-neighbor-postant-guard0000','midpoint-group-opt0030'] if angle<134.75 else ['midpoint-group-opt0030','direct-broad-normal0000']
def load(t):
 p=D/(t+'-parts');r=json.load(open(p/'contact-receipt2030.json'));d={}
 for q in r['rows']:
  k=(q['A'],q['B']);d[k]={(w['parentA'],w['parentB'])for w in json.load(gzip.open(p/(k[0]+'--'+k[1]+'-ledger.json.gz')))['witnesses']}
 return r,d
ra,a=load(ends[0]);rb,b=load(ends[1]);rc,c=load(tag);rows=[]
for k,C in c.items():
 A=a[k];B=b[k];U=A|B;I=A&B
 if A or B or C:rows.append(dict(A=k[0],B=k[1],lower=len(A),upper=len(B),sample=len(C),novelVsUnion=len(C-U),novelPairs=sorted(C-U),lostVsBoth=len(I-C),lostBothPairs=sorted(I-C)))
out=dict(scope=__doc__,angle=angle,tag=tag,anchors=ends,external=rc['externalNew'],internal=rc['internalNew'],unresolved=rc['unresolved'],novelVsUnion=sum(x['novelVsUnion']for x in rows),rows=rows,releaseReady=False);(G/(tag+'-sample-contact0030.json')).write_text(json.dumps(out,indent=2));print({k:v for k,v in out.items()if k!='rows'})
